use std::process::ExitCode;

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    if super::is_help(&args) {
        println!("Usage: spades bwa-mem2 <index|mem|version> [ARGS]");
        return ExitCode::SUCCESS;
    }
    let Some(argv) = super::utf8_args("bwa-mem2", args) else {
        return ExitCode::FAILURE;
    };
    ExitCode::from(bwa_mem2_pure_rs::bwa_mem2::main::main(&argv) as u8)
}
