// NCBI NGS version-1 ABI declarations adapted from ngs-sdk/ngs/itf.
// Those NCBI interface declarations are United States Government work.

use crate::common::utils::logger::workflow::eprintln;

use std::{
    cell::UnsafeCell,
    ffi::{CStr, CString, c_char, c_void},
    io,
    os::unix::ffi::OsStrExt,
    path::Path,
    ptr::NonNull,
    sync::OnceLock,
};

#[repr(C)]
struct ErrorBlock {
    kind: u32,
    message: [c_char; 4096],
}

impl ErrorBlock {
    fn new() -> Self {
        Self {
            kind: 0,
            message: [0; 4096],
        }
    }

    fn check(&self) -> io::Result<()> {
        if self.kind == 0 {
            return Ok(());
        }
        let bytes = self.message.map(|value| value as u8);
        let end = bytes
            .iter()
            .position(|&byte| byte == 0)
            .unwrap_or(bytes.len());
        Err(io::Error::other(format!(
            "NCBI SRA: {}",
            String::from_utf8_lossy(&bytes[..end]),
        )))
    }
}

#[repr(C)]
struct VTable {
    class_name: *const c_char,
    interface_name: *const c_char,
    minor_version: usize,
    parent: *const VTable,
    cache: UnsafeCell<*const c_void>,
}

#[repr(C)]
struct Header {
    table: *const VTable,
}

type Handle = *mut Header;
type OpenReadCollection = unsafe extern "C" fn(*const c_char, *mut ErrorBlock) -> Handle;
type Release = unsafe extern "C" fn(Handle, *mut ErrorBlock);
type Next = unsafe extern "C" fn(Handle, *mut ErrorBlock) -> bool;
type GetString = unsafe extern "C" fn(Handle, *mut ErrorBlock) -> Handle;
type GetRange = unsafe extern "C" fn(Handle, *mut ErrorBlock, u64, u64) -> Handle;

#[repr(C)]
struct RefcountTable {
    base: VTable,
    release: Release,
}

#[repr(C)]
struct CollectionTable {
    base: VTable,
    // get_name, get_read_groups, get_read_group, get_references, get_reference,
    // get_alignment, get_alignments
    before_alignment_count: [*const c_void; 7],
    alignment_count: unsafe extern "C" fn(Handle, *mut ErrorBlock, bool, bool) -> u64,
    // get_align_range, get_read
    before_reads: [*const c_void; 2],
    reads: unsafe extern "C" fn(Handle, *mut ErrorBlock, bool, bool, bool) -> Handle,
}

#[repr(C)]
struct ReadTable {
    base: VTable,
    get_id: *const c_void,
    num_fragments: unsafe extern "C" fn(Handle, *mut ErrorBlock) -> u32,
    get_category: *const c_void,
    get_read_group: *const c_void,
    name: GetString,
    get_bases: *const c_void,
    get_quals: *const c_void,
    next: Next,
}

#[repr(C)]
struct FragmentTable {
    base: VTable,
    get_id: *const c_void,
    bases: GetRange,
    qualities: GetRange,
    next: Next,
}

#[repr(C)]
struct StringTable {
    base: VTable,
    data: unsafe extern "C" fn(Handle, *mut ErrorBlock) -> *const u8,
    size: unsafe extern "C" fn(Handle, *mut ErrorBlock) -> usize,
}

fn open_function() -> io::Result<OpenReadCollection> {
    static OPEN: OnceLock<Option<OpenReadCollection>> = OnceLock::new();
    OPEN.get_or_init(|| {
        [
            #[cfg(not(target_vendor = "apple"))]
            c"libncbi-ngs.so.3",
            #[cfg(not(target_vendor = "apple"))]
            c"libncbi-ngs.so",
            #[cfg(not(target_vendor = "apple"))]
            c"libncbi-vdb.so.3",
            #[cfg(not(target_vendor = "apple"))]
            c"libncbi-vdb.so.2",
            #[cfg(not(target_vendor = "apple"))]
            c"libncbi-vdb.so",
            c"libncbi-ngs.dylib",
            #[cfg(target_vendor = "apple")]
            c"libncbi-vdb.3.dylib",
            #[cfg(target_vendor = "apple")]
            c"libncbi-vdb.2.dylib",
            c"libncbi-vdb.dylib",
        ]
        .into_iter()
        .find_map(|name| unsafe {
            let library = NonNull::new(libc::dlopen(name.as_ptr(), libc::RTLD_NOW | libc::RTLD_LOCAL))?;
            let symbol = libc::dlsym(library.as_ptr(), c"NCBI_NGS_OpenReadCollection".as_ptr());
            if symbol.is_null() {
                libc::dlclose(library.as_ptr());
                return None;
            }
            // Keep the successful library loaded for the lifetime of the process.
            Some(std::mem::transmute::<*mut c_void, OpenReadCollection>(symbol))
        })
    })
    .ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::Unsupported,
            "SRA input requires the installed NCBI VDB/NGS shared library with NGS version-1 support",
        )
    })
}

struct Object {
    raw: NonNull<Header>,
    release: Release,
}

// These NGS handles have exclusive owners. The backend permits moving a reader to
// another thread, as SPAdes' asynchronous file readers do. No handle is shared.
unsafe impl Send for Object {}

impl Object {
    fn from_raw(raw: Handle) -> io::Result<Self> {
        let raw =
            NonNull::new(raw).ok_or_else(|| io::Error::other("NCBI SRA returned no object"))?;
        let table = Self::find_table(raw, c"NGS_Refcount_v1")?.cast::<RefcountTable>();
        Ok(Self {
            raw,
            // The named version-1 interface guarantees the release slot.
            release: unsafe { table.as_ref() }.release,
        })
    }

    fn find_table(raw: NonNull<Header>, name: &CStr) -> io::Result<NonNull<VTable>> {
        // Every NGS version-1 object starts with a pointer to its static interface table.
        let mut table = unsafe { raw.as_ref() }.table;
        while let Some(current) = NonNull::new(table.cast_mut()) {
            let interface = unsafe { current.as_ref() };
            if !interface.interface_name.is_null()
                && unsafe { CStr::from_ptr(interface.interface_name) } == name
            {
                return Ok(current);
            }
            table = interface.parent;
        }
        Err(io::Error::new(
            io::ErrorKind::Unsupported,
            format!(
                "NCBI SRA lacks the {} ABI interface",
                name.to_string_lossy()
            ),
        ))
    }

    fn call<T>(&self, action: impl FnOnce(Handle, &mut ErrorBlock) -> T) -> io::Result<T> {
        let mut error = ErrorBlock::new();
        let value = action(self.raw.as_ptr(), &mut error);
        error.check()?;
        Ok(value)
    }
}

impl Drop for Object {
    fn drop(&mut self) {
        let mut error = ErrorBlock::new();
        unsafe { (self.release)(self.raw.as_ptr(), &mut error) };
    }
}

fn string(raw: Handle) -> io::Result<Vec<u8>> {
    let value = Object::from_raw(raw)?;
    let table = Object::find_table(value.raw, c"NGS_String_v1")?.cast::<StringTable>();
    let table = unsafe { table.as_ref() };
    let length = value.call(|this, error| unsafe { (table.size)(this, error) })?;
    if length == 0 {
        return Ok(Vec::new());
    }
    let bytes = value.call(|this, error| unsafe { (table.data)(this, error) })?;
    if bytes.is_null() || length > isize::MAX as usize {
        return Err(io::Error::other("Invalid string from NCBI SRA"));
    }
    // Copy the C range while the string object, which owns its storage, is alive.
    Ok(unsafe { std::slice::from_raw_parts(bytes, length) }.to_vec())
}

pub(super) struct Reads {
    iterator: Object,
    _collection: Object,
    next_read: Next,
    next_fragment: Next,
    num_fragments: unsafe extern "C" fn(Handle, *mut ErrorBlock) -> u32,
    name: GetString,
    bases: GetRange,
    qualities: GetRange,
}

impl Reads {
    pub(super) fn open(path: &Path) -> io::Result<Self> {
        let open = open_function()?;
        let path = std::path::absolute(path)?;
        let name = CString::new(path.as_os_str().as_bytes())?;
        let mut error = ErrorBlock::new();
        let collection = unsafe { open(name.as_ptr(), &mut error) };
        error.check()?;
        let collection = Object::from_raw(collection)?;
        let table =
            Object::find_table(collection.raw, c"NGS_ReadCollection_v1")?.cast::<CollectionTable>();
        let table = unsafe { table.as_ref() };
        let aligned = collection
            .call(|this, error| unsafe { (table.alignment_count)(this, error, true, false) })?;
        if aligned > 0 {
            eprintln!(
                "SRA input file {} contains aligned sequences, reading will be slow",
                path.display()
            );
        }
        let iterator = collection
            .call(|this, error| unsafe { (table.reads)(this, error, true, true, true) })?;
        let iterator = Object::from_raw(iterator)?;
        let read = Object::find_table(iterator.raw, c"NGS_Read_v1")?.cast::<ReadTable>();
        let frag = Object::find_table(iterator.raw, c"NGS_Fragment_v1")?.cast::<FragmentTable>();
        let (read, frag) = unsafe { (read.as_ref(), frag.as_ref()) };
        Ok(Self {
            iterator,
            _collection: collection,
            next_read: read.next,
            next_fragment: frag.next,
            num_fragments: read.num_fragments,
            name: read.name,
            bases: frag.bases,
            qualities: frag.qualities,
        })
    }

    pub(super) fn next_read(&mut self) -> io::Result<bool> {
        self.iterator
            .call(|this, error| unsafe { (self.next_read)(this, error) })
    }

    pub(super) fn next_fragment(&mut self) -> io::Result<bool> {
        self.iterator
            .call(|this, error| unsafe { (self.next_fragment)(this, error) })
    }

    pub(super) fn num_fragments(&self) -> io::Result<u32> {
        self.iterator
            .call(|this, error| unsafe { (self.num_fragments)(this, error) })
    }

    pub(super) fn name(&self) -> io::Result<Vec<u8>> {
        string(
            self.iterator
                .call(|this, error| unsafe { (self.name)(this, error) })?,
        )
    }

    pub(super) fn bases(&self) -> io::Result<Vec<u8>> {
        string(
            self.iterator
                .call(|this, error| unsafe { (self.bases)(this, error, 0, u64::MAX) })?,
        )
    }

    pub(super) fn qualities(&self) -> io::Result<Vec<u8>> {
        string(
            self.iterator
                .call(|this, error| unsafe { (self.qualities)(this, error, 0, u64::MAX) })?,
        )
    }
}
