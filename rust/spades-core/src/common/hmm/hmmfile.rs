// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    ffi::{CStr, CString},
    fs::File,
    io::{self, Read},
    path::Path,
};

use hmmer_pure_rs::{
    Alphabet as HmmerAlphabet, Hmm as HmmerModel, Sequence, SequenceModelBuilder, SequenceScoring,
    alphabet::{AlphabetType, DSQ_ILLEGAL, DSQ_SENTINEL},
    bg::AMINO_FREQUENCIES,
    errors::HmmerError,
    hmm::{P7_GA1, P7_GA2},
    hmmfile::HmmReader,
    logsum::{LogsumScope, p7_flogsuminit},
    pressed::pressed_h3m_path,
    sequence::{SeqFile, SeqFileErrorKind, SequenceFormat},
    sequence_query::ScoreMatrixSource,
    ssi::{path_with_appended_suffix, read_ssi_path},
    util::simd_env,
};

pub(super) fn initialize() {
    simd_env::scoped(p7_flogsuminit);
}

/// Preserve the initialization order of the native PathRacer invocation
/// independently of any other HMMER clients in the same process.
pub(crate) struct HmmerLogsumScope(LogsumScope);

impl HmmerLogsumScope {
    pub(crate) fn new() -> io::Result<Self> {
        Ok(Self(LogsumScope::new()))
    }

    pub(crate) fn scoped<T>(&self, run: impl FnOnce() -> T) -> T {
        simd_env::scoped(|| self.0.scoped(run))
    }
}

pub(super) fn failure(error: HmmerError, operation: &str) -> io::Error {
    let kind = match &error {
        HmmerError::Io(error) => error.kind(),
        HmmerError::NotFound(_) => io::ErrorKind::NotFound,
        HmmerError::SeqFile(error) if error.kind == SeqFileErrorKind::NotFound => {
            io::ErrorKind::NotFound
        }
        HmmerError::Alloc => io::ErrorKind::OutOfMemory,
        _ => io::ErrorKind::InvalidData,
    };
    io::Error::new(kind, format!("{operation}: {error}"))
}

pub(super) fn cstring(data: impl Into<Vec<u8>>) -> io::Result<CString> {
    CString::new(data).map_err(|error| io::Error::new(io::ErrorKind::InvalidInput, error))
}

/// A model, its alphabet, and the C string metadata exposed by the SPAdes API.
pub struct Hmm {
    pub(super) model: HmmerModel,
    pub(super) alphabet: HmmerAlphabet,
    name: CString,
    description: Option<CString>,
    accession: Option<CString>,
    consensus: Option<CString>,
}

impl Hmm {
    fn new(model: HmmerModel) -> io::Result<Self> {
        let mut alphabet = HmmerAlphabet::new(model.abc_type)
            .map_err(|error| failure(error, "creating model alphabet"))?;
        // Easel's raw alphabet does not ignore input whitespace. The FASTA
        // reader applies its own format-specific whitespace handling.
        for &byte in b" \t\r\n" {
            alphabet.inmap[usize::from(byte)] = DSQ_ILLEGAL;
        }
        let name = cstring(model.name.as_bytes())?;
        let description = model
            .desc
            .as_ref()
            .map(|value| cstring(value.as_bytes()))
            .transpose()?;
        let accession = model
            .acc
            .as_ref()
            .map(|value| cstring(value.as_bytes()))
            .transpose()?;
        // HMMER stores this annotation one-based, with room for a trailing NUL.
        let consensus = model
            .consensus
            .as_ref()
            .map(|value| {
                let residues = value.get(1..=model.m).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "short HMM consensus")
                })?;
                cstring(residues)
            })
            .transpose()?;
        Ok(Self {
            model,
            alphabet,
            name,
            description,
            accession,
            consensus,
        })
    }

    pub fn length(&self) -> usize {
        self.model.m
    }

    pub fn name(&self) -> &CStr {
        &self.name
    }

    pub fn desc(&self) -> Option<&CStr> {
        self.description.as_deref()
    }

    pub fn acc(&self) -> Option<&CStr> {
        self.accession.as_deref()
    }

    pub fn is_amino(&self) -> bool {
        self.alphabet.abc_type == AlphabetType::Amino
    }

    pub fn consensus(&self) -> Option<&CStr> {
        self.consensus.as_deref()
    }

    /// Returns HMMER's GA2 cutoff for local alignment or GA1 for global alignment.
    pub fn ga_cutoff(&self, local: bool) -> f32 {
        self.model.cutoff[if local { P7_GA2 } else { P7_GA1 }]
    }

    pub fn alphabet_size(&self) -> usize {
        self.alphabet.k
    }

    pub fn alphabet_input_map(&self) -> &[u8; 128] {
        &self.alphabet.inmap
    }

    /// Returns MM, MI, MD, IM, II, DM, and DD transition probabilities.
    pub fn transitions(&self, node: usize) -> &[f32; 7] {
        &self.model.t[node]
    }

    pub fn match_emissions(&self, node: usize) -> &[f32] {
        &self.model.mat[node]
    }

    pub fn insert_emissions(&self, node: usize) -> &[f32] {
        &self.model.ins[node]
    }
}

pub fn amino_frequencies() -> [f32; 20] {
    AMINO_FREQUENCIES
}

pub struct HmmFile {
    source: HmmReader<'static>,
}

pub fn open_file(path: &Path) -> io::Result<HmmFile> {
    initialize();
    open_file_for_pathracer(path)
}

// Upstream PathRacer leaves HMMER initialization to its native algorithms.
pub(crate) fn open_file_for_pathracer(path: &Path) -> io::Result<HmmFile> {
    let input: Box<dyn Read> = if path == Path::new("-") {
        Box::new(io::stdin())
    } else {
        let pressed_path = pressed_h3m_path(path);
        if path.extension().is_none_or(|ext| ext != "gz") {
            if let Ok(pressed) = File::open(pressed_path) {
                for extension in [".h3f", ".h3p"] {
                    File::open(path_with_appended_suffix(path, extension))?;
                }
                read_ssi_path(&path_with_appended_suffix(path, ".h3i"))
                    .map_err(|error| failure(error, "opening pressed HMM index"))?;
                Box::new(pressed)
            } else {
                Box::new(File::open(path)?)
            }
        } else {
            Box::new(File::open(path)?)
        }
    };
    let source = HmmReader::new(input)
        .map_err(|error| failure(error, &format!("opening HMM file {}", path.display())))?;
    Ok(HmmFile {
        source: source.allow_mixed_alphabets(true).allow_hmmer2(true),
    })
}

impl HmmFile {
    pub fn read(&mut self) -> io::Result<Option<Hmm>> {
        self.source
            .read()
            .map_err(|error| failure(error, "reading HMM model"))?
            .map(Hmm::new)
            .transpose()
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Alphabet {
    Dna,
    Amino,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum ScoreSystem {
    #[default]
    Default,
    Pam30,
    Pam70,
    Pam120,
    Pam240,
    Blosum45,
    Blosum50,
    Blosum62,
    Blosum80,
    Blosum90,
}

impl ScoreSystem {
    fn score_name(self, alphabet: Alphabet) -> &'static str {
        match self {
            Self::Default if alphabet == Alphabet::Dna => "DNA1",
            Self::Default | Self::Blosum62 => "BLOSUM62",
            Self::Pam30 => "PAM30",
            Self::Pam70 => "PAM70",
            Self::Pam120 => "PAM120",
            Self::Pam240 => "PAM240",
            Self::Blosum45 => "BLOSUM45",
            Self::Blosum50 => "BLOSUM50",
            Self::Blosum80 => "BLOSUM80",
            Self::Blosum90 => "BLOSUM90",
        }
    }
}

pub struct HmmSequenceBuilder {
    builder: SequenceModelBuilder,
}

impl HmmSequenceBuilder {
    pub fn new(alphabet: Alphabet, score: ScoreSystem, popen: f64, pext: f64) -> io::Result<Self> {
        initialize();
        Self::new_for_pathracer(alphabet, score, popen, pext)
    }

    pub(crate) fn new_for_pathracer(
        alphabet: Alphabet,
        score: ScoreSystem,
        popen: f64,
        pext: f64,
    ) -> io::Result<Self> {
        let mut scoring = match alphabet {
            Alphabet::Dna => SequenceScoring::nucleotide(),
            Alphabet::Amino => SequenceScoring::protein(),
        };
        scoring.matrix = ScoreMatrixSource::Builtin(score.score_name(alphabet).into());
        scoring.popen = popen;
        scoring.pextend = pext;
        let alphabet = match alphabet {
            Alphabet::Dna => AlphabetType::Dna,
            Alphabet::Amino => AlphabetType::Amino,
        };
        let builder = SequenceModelBuilder::new(alphabet, &scoring, 42)
            .map_err(|error| failure(error, "creating model builder"))?;
        Ok(Self { builder })
    }

    pub fn from_string(
        &self,
        name: &CStr,
        sequence: &CStr,
        desc: Option<&CStr>,
    ) -> io::Result<Hmm> {
        let sequence = digitize(name, sequence, desc, self.builder.alphabet())?;
        self.build(&sequence)
    }

    pub fn from_sequence(&self, sequence: &mut DigitalSequence<'_>) -> io::Result<Hmm> {
        assert!(
            std::ptr::eq(self, sequence.builder),
            "sequence alphabet must match the builder"
        );
        self.build(&sequence.sequence)
    }

    fn build(&self, sequence: &Sequence) -> io::Result<Hmm> {
        let hmm = simd_env::scoped(|| self.builder.build(sequence))
            .map_err(|error| failure(error, "building a digital sequence model"))?;
        Hmm::new(hmm)
    }
}

pub(super) fn digitize(
    name: &CStr,
    data: &CStr,
    description: Option<&CStr>,
    alphabet: &HmmerAlphabet,
) -> io::Result<Sequence> {
    let mut dsq = Vec::with_capacity(data.to_bytes().len() + 2);
    dsq.push(DSQ_SENTINEL);
    for &byte in data.to_bytes() {
        let code = alphabet.digitize_symbol(byte);
        if usize::from(code) < alphabet.kp {
            dsq.push(code);
        } else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid HMMER residue 0x{byte:02x}"),
            ));
        }
    }
    dsq.push(DSQ_SENTINEL);
    let mut sequence = Sequence::from_digital(name.to_string_lossy(), dsq)
        .map_err(|error| failure(error, "digitizing HMMER sequence"))?;
    if let Some(description) = description {
        sequence.desc = description.to_string_lossy().into_owned();
    }
    Ok(sequence)
}

pub struct FastaFile {
    source: SeqFile<Box<dyn Read>>,
    alphabet: Option<AlphabetType>,
}

impl FastaFile {
    pub fn open(path: &Path) -> io::Result<Self> {
        let source = SeqFile::open(path, Some(SequenceFormat::Fasta))
            .map_err(|error| failure(error, &format!("opening query FASTA {}", path.display())))?;
        Ok(Self {
            source,
            alphabet: None,
        })
    }

    pub fn read<'b>(
        &mut self,
        builder: &'b HmmSequenceBuilder,
    ) -> io::Result<Option<DigitalSequence<'b>>> {
        let alphabet = builder.builder.alphabet();
        if self.alphabet != Some(alphabet.abc_type) {
            self.source
                .set_digital(alphabet)
                .map_err(|error| failure(error, "setting query FASTA alphabet"))?;
            self.alphabet = Some(alphabet.abc_type);
        }
        let mut sequence = Sequence::new();
        if !self
            .source
            .read(&mut sequence)
            .map_err(|error| failure(error, "reading query FASTA"))?
        {
            return Ok(None);
        }
        let name = cstring(sequence.name.as_bytes())?;
        Ok(Some(DigitalSequence {
            sequence,
            builder,
            name,
        }))
    }
}

pub struct DigitalSequence<'a> {
    sequence: Sequence,
    builder: &'a HmmSequenceBuilder,
    name: CString,
}

impl DigitalSequence<'_> {
    pub fn name(&self) -> &CStr {
        &self.name
    }

    pub fn set_name(&mut self, name: &CStr) -> io::Result<()> {
        self.name = name.to_owned();
        self.sequence.name = name.to_string_lossy().into_owned();
        Ok(())
    }

    pub fn length(&self) -> usize {
        self.sequence.n
    }
}
