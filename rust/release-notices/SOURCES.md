# Supplemental release notices

These are the upstream notice files absent from the pinned SPAdes tree or the locked Cargo package archives. The staging helper collects the notices already present in those trees separately.

| Component | Notice source |
| --- | --- |
| BooPHF | [Initial BBHash LICENSE](https://github.com/rizkg/BBHash/blob/3356d9d7a8c9e1b03f15397f26167a969c955f92/LICENSE) |
| CQF | [2017 CQF LICENSE](https://github.com/saltsystemslab/cqf/blob/0f937c75f2d35970f5ad19f7ac43aee687673853/LICENSE) |
| noodles-bam 0.88.0 and noodles-sam 0.84.0 | [Notice at their published Cargo revision](https://github.com/zaeleus/noodles/blob/27b7952f49597fdb2d323dbf83a3c35456529d78/LICENSE.txt) |
| noodles-bgzf 0.46.0 and noodles-core 0.19.0 | [Notice at their published Cargo revision](https://github.com/zaeleus/noodles/blob/330190ac5c2edc6fa9005ff46836cd90b1dced59/LICENSE.txt) |
| noodles-csi 0.55.0 | [Notice at its published Cargo revision](https://github.com/zaeleus/noodles/blob/6c0a14e7859507b9179f32fe0c5d763d3ee4e6fa/LICENSE.txt) |

The SPAdes CQF import commit `14f3889cc` omits the upstream revision, so the file above is a contemporaneous upstream notice. BooPHF also has a separate Xorshift notice embedded in its vendored header. The Edlib port ships with its license and source provenance. [Edlib notice](../edlib/README.md)
