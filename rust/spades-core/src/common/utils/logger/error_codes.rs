// Copyright (c) 2025 SPAdes team
// All Rights Reserved. See upstream LICENSE for details.

/// Exit status for failures handled by the pipeline.
/// Values 64 through 127 suppress the upstream bug report message.
#[repr(i8)]
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum ErrorCodes {
    GeneralError = -1,
    InvalidInputFormat = 64,
    InputFileNotFound = 65,
    IoError = 66,
    InvalidParameter = 67,
    MemoryLimitExceeded = 68,
}
