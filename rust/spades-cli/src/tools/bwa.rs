use std::ffi::OsStr;
use std::os::raw::{c_char, c_int};
use std::process::ExitCode;

unsafe extern "C" {
    fn spades_bwa_main(argc: c_int, argv: *mut *mut c_char) -> c_int;
}

pub(super) fn dispatch(args: super::ToolArgs) -> ExitCode {
    let help = super::is_help(&args);
    let mut storage = vec![b"spades-bwa\0".to_vec()];
    let args = if help { Vec::new().into_iter() } else { args };
    for arg in args {
        let Some(mut bytes) = argument_bytes(&arg) else {
            eprintln!("BWA argument cannot be represented in the system code page");
            return ExitCode::FAILURE;
        };
        bytes.push(0);
        storage.push(bytes);
    }
    let Ok(argc) = c_int::try_from(storage.len()) else {
        eprintln!("Too many BWA arguments");
        return ExitCode::FAILURE;
    };
    let mut argv: Vec<_> = storage
        .iter_mut()
        .map(|arg| arg.as_mut_ptr().cast())
        .collect();
    argv.push(std::ptr::null_mut());
    // BWA parses mutable C argv and can close stdout. Run it only as a CLI command.
    let status = unsafe { spades_bwa_main(argc, argv.as_mut_ptr()) };
    if help {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(status as u8)
    }
}

#[cfg(not(windows))]
fn argument_bytes(arg: &OsStr) -> Option<Vec<u8>> {
    Some(arg.as_encoded_bytes().to_vec())
}

#[cfg(windows)]
fn argument_bytes(arg: &OsStr) -> Option<Vec<u8>> {
    use std::os::windows::ffi::OsStrExt;

    #[link(name = "kernel32")]
    unsafe extern "system" {
        fn WideCharToMultiByte(
            code_page: u32,
            flags: u32,
            wide: *const u16,
            wide_len: i32,
            output: *mut u8,
            output_len: i32,
            default_char: *const u8,
            used_default: *mut i32,
        ) -> i32;
    }

    // Match the narrow argv of the former C executable by using CP_ACP.
    let wide: Vec<_> = arg.encode_wide().collect();
    if wide.is_empty() {
        return Some(Vec::new());
    }
    let wide_len = i32::try_from(wide.len()).ok()?;
    let convert = |output, output_len| unsafe {
        WideCharToMultiByte(
            0,
            0,
            wide.as_ptr(),
            wide_len,
            output,
            output_len,
            std::ptr::null(),
            std::ptr::null_mut(),
        )
    };
    let len = convert(std::ptr::null_mut(), 0);
    if len == 0 {
        return None;
    }
    let mut bytes = vec![0; len as usize];
    (convert(bytes.as_mut_ptr(), len) == len).then_some(bytes)
}
