//! Processor-specific floating point setup matching HMMER's `impl_Init()`.

/// Enable the SSE floating point mode used by C HMMER (`impl_Init`).
///
/// On x86/x86_64, sets MXCSR flush-to-zero (FTZ) and denormals-are-zero (DAZ)
/// so subnormals are treated as zero. On aarch64, sets FPCR.FZ, which flushes
/// subnormal inputs and outputs alike, so the SSE kernels (run there over NEON,
/// see `simd::sse`) round exactly as they do on x86. No-op elsewhere.
pub fn init() {
    #[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
    unsafe {
        set_x86_flush_zero();
    }
    #[cfg(target_arch = "aarch64")]
    // SAFETY: only sets the per-thread FPCR.FZ mode bit; see the function.
    unsafe {
        set_aarch64_flush_zero();
    }
}

/// Runs an operation and restores the calling thread's floating point mode.
pub fn scoped<T>(run: impl FnOnce() -> T) -> T {
    #[cfg(any(target_arch = "aarch64", target_arch = "x86", target_arch = "x86_64"))]
    let _restore = RestoreControl(read_control());
    run()
}

#[cfg(any(target_arch = "aarch64", target_arch = "x86", target_arch = "x86_64"))]
struct RestoreControl(ControlWord);

#[cfg(any(target_arch = "aarch64", target_arch = "x86", target_arch = "x86_64"))]
impl Drop for RestoreControl {
    fn drop(&mut self) {
        // SAFETY: This is a control word read from the same thread.
        unsafe { write_control(self.0) };
    }
}

#[cfg(target_arch = "aarch64")]
type ControlWord = u64;

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
type ControlWord = u32;

#[cfg(target_arch = "aarch64")]
fn read_control() -> ControlWord {
    let fpcr;
    // SAFETY: FPCR is the calling thread's floating point control register.
    unsafe {
        std::arch::asm!("mrs {}, fpcr", out(reg) fpcr, options(nomem, nostack, preserves_flags))
    };
    fpcr
}

#[cfg(target_arch = "aarch64")]
unsafe fn write_control(fpcr: ControlWord) {
    // SAFETY: The caller supplies a valid FPCR value for this thread.
    unsafe {
        std::arch::asm!("msr fpcr, {}", in(reg) fpcr, options(nomem, nostack, preserves_flags))
    };
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
fn read_control() -> ControlWord {
    let mut csr = 0u32;
    // SAFETY: The instruction stores MXCSR into the local 32-bit word.
    unsafe { std::arch::asm!("stmxcsr [{}]", in(reg) &mut csr, options(nostack, preserves_flags)) };
    csr
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
unsafe fn write_control(csr: ControlWord) {
    // SAFETY: The caller supplies a valid MXCSR value for this thread.
    unsafe { std::arch::asm!("ldmxcsr [{}]", in(reg) &csr, options(nostack, preserves_flags)) };
}

#[cfg(target_arch = "aarch64")]
unsafe fn set_aarch64_flush_zero() {
    // SAFETY: Changing only FPCR.FZ preserves the other control bits.
    unsafe { write_control(read_control() | (1 << 24)) };
}

#[cfg(any(target_arch = "x86", target_arch = "x86_64"))]
unsafe fn set_x86_flush_zero() {
    const MXCSR_DAZ: u32 = 1 << 6;
    const MXCSR_FTZ: u32 = 1 << 15;
    // SAFETY: These are the same mode bits HMMER sets in impl_Init.
    unsafe { write_control(read_control() | MXCSR_DAZ | MXCSR_FTZ) };
}
