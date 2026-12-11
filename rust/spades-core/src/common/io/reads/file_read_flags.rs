// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2020-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
#[repr(u8)]
pub enum OffsetType {
    UnknownOffset = 0,
    PhredOffset = 33,
    SolexaOffset = 64,
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct FileReadFlags {
    pub offset: OffsetType,
    pub use_name: bool,
    pub use_comment: bool,
    pub use_quality: bool,
    pub validate: bool,
    pub paired: bool,
}

impl FileReadFlags {
    pub const fn empty() -> Self {
        Self::new(OffsetType::PhredOffset, false, false, false, false)
    }

    pub const fn only_names() -> Self {
        Self::new(OffsetType::PhredOffset, true, false, false, false)
    }

    pub const fn only_comments() -> Self {
        Self::new(OffsetType::PhredOffset, false, true, false, false)
    }

    pub const fn names_and_comments() -> Self {
        Self::new(OffsetType::PhredOffset, true, true, false, false)
    }

    pub const fn with_offset(offset: OffsetType) -> Self {
        Self::new(offset, true, true, true, true)
    }

    pub const fn with_name_and_quality(
        offset: OffsetType,
        use_name: bool,
        use_quality: bool,
    ) -> Self {
        Self::new(offset, use_name, use_name, use_quality, true)
    }

    pub const fn new(
        offset: OffsetType,
        use_name: bool,
        use_comment: bool,
        use_quality: bool,
        validate: bool,
    ) -> Self {
        Self {
            offset,
            use_name,
            use_comment,
            use_quality,
            validate,
            paired: false,
        }
    }
}

impl Default for FileReadFlags {
    fn default() -> Self {
        Self::new(OffsetType::PhredOffset, true, true, true, true)
    }
}
