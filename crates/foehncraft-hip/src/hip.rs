//! A small binding of the AMD HIP runtime (`libamdhip64`) and HIPRTC,
//! loaded at run time, so that a build needs no ROCm installation (as the
//! CUDA backend needs no CUDA toolkit). Only what the backends use: device,
//! memory on the null stream, code-object modules, kernel launches, events.
//!
//! The types mirror the subset of `cudarc` that `foehncraft-cuda` uses
//! (context, stream, device slice, launch builder), so the AMD backends are
//! the NVIDIA ones line for line with other names.

use anyhow::{Context as _, Result, bail, ensure};
use std::ffi::{CStr, CString, c_char, c_int, c_uint, c_void};
use std::marker::PhantomData;
use std::ops::{Bound, RangeBounds};
use std::path::{Path, PathBuf};
use std::sync::{Arc, OnceLock};

type Err = c_int;
type Stream = *mut c_void;
type Module = *mut c_void;
type Function = *mut c_void;
type Event = *mut c_void;
type Rtc = *mut c_void;

const MEMCPY_HOST_TO_DEVICE: c_int = 1;
const MEMCPY_DEVICE_TO_HOST: c_int = 2;
const MEMCPY_DEVICE_TO_DEVICE: c_int = 3;

/// The entry points of `libamdhip64` this crate calls.
struct Api {
    _lib: libloading::Library,
    init: unsafe extern "C" fn(c_uint) -> Err,
    get_device_count: unsafe extern "C" fn(*mut c_int) -> Err,
    set_device: unsafe extern "C" fn(c_int) -> Err,
    device_get_name: unsafe extern "C" fn(*mut c_char, c_int, c_int) -> Err,
    device_total_mem: unsafe extern "C" fn(*mut usize, c_int) -> Err,
    malloc: unsafe extern "C" fn(*mut *mut c_void, usize) -> Err,
    free: unsafe extern "C" fn(*mut c_void) -> Err,
    memcpy_async: unsafe extern "C" fn(*mut c_void, *const c_void, usize, c_int, Stream) -> Err,
    memset_async: unsafe extern "C" fn(*mut c_void, c_int, usize, Stream) -> Err,
    stream_synchronize: unsafe extern "C" fn(Stream) -> Err,
    module_load_data: unsafe extern "C" fn(*mut Module, *const c_void) -> Err,
    module_unload: unsafe extern "C" fn(Module) -> Err,
    module_get_function: unsafe extern "C" fn(*mut Function, Module, *const c_char) -> Err,
    #[allow(clippy::type_complexity)]
    module_launch_kernel: unsafe extern "C" fn(
        Function,
        c_uint,
        c_uint,
        c_uint,
        c_uint,
        c_uint,
        c_uint,
        c_uint,
        Stream,
        *mut *mut c_void,
        *mut *mut c_void,
    ) -> Err,
    event_create: unsafe extern "C" fn(*mut Event) -> Err,
    event_record: unsafe extern "C" fn(Event, Stream) -> Err,
    event_synchronize: unsafe extern "C" fn(Event) -> Err,
    event_elapsed_time: unsafe extern "C" fn(*mut f32, Event, Event) -> Err,
    event_destroy: unsafe extern "C" fn(Event) -> Err,
    get_error_string: unsafe extern "C" fn(Err) -> *const c_char,
}

/// Library names of the HIP runtime, newest first.
#[cfg(windows)]
const LIBS: &[&str] = &["amdhip64_7.dll", "amdhip64_6.dll", "amdhip64.dll"];
#[cfg(not(windows))]
const LIBS: &[&str] = &["libamdhip64.so", "libamdhip64.so.7", "libamdhip64.so.6"];

#[cfg(windows)]
const RTC_LIBS: &[&str] = &[
    "hiprtc0701.dll",
    "hiprtc0700.dll",
    "hiprtc0605.dll",
    "hiprtc.dll",
];
#[cfg(not(windows))]
const RTC_LIBS: &[&str] = &["libhiprtc.so", "libhiprtc.so.7", "libhiprtc.so.6"];

fn open(names: &[&str]) -> Result<libloading::Library> {
    let mut last = None;
    for n in names {
        // SAFETY: loading the vendor runtime library; its initialisers are
        // those of any HIP program.
        match unsafe { libloading::Library::new(*n) } {
            Ok(l) => return Ok(l),
            Err(e) => last = Some(e),
        }
    }
    bail!(
        "{} not found ({}); install ROCm (Linux) or the HIP SDK (Windows)",
        names[0],
        last.map_or_else(String::new, |e| e.to_string())
    )
}

macro_rules! sym {
    ($lib:expr, $name:literal) => {
        // SAFETY: the symbol has the C signature of the HIP headers that
        // the field it is assigned to declares.
        *unsafe { $lib.get($name) }.with_context(|| {
            format!(
                "symbol {} in the HIP runtime",
                String::from_utf8_lossy($name)
            )
        })?
    };
}

impl Api {
    fn load() -> Result<Self> {
        let lib = open(LIBS)?;
        Ok(Self {
            init: sym!(lib, b"hipInit\0"),
            get_device_count: sym!(lib, b"hipGetDeviceCount\0"),
            set_device: sym!(lib, b"hipSetDevice\0"),
            device_get_name: sym!(lib, b"hipDeviceGetName\0"),
            device_total_mem: sym!(lib, b"hipDeviceTotalMem\0"),
            malloc: sym!(lib, b"hipMalloc\0"),
            free: sym!(lib, b"hipFree\0"),
            memcpy_async: sym!(lib, b"hipMemcpyAsync\0"),
            memset_async: sym!(lib, b"hipMemsetAsync\0"),
            stream_synchronize: sym!(lib, b"hipStreamSynchronize\0"),
            module_load_data: sym!(lib, b"hipModuleLoadData\0"),
            module_unload: sym!(lib, b"hipModuleUnload\0"),
            module_get_function: sym!(lib, b"hipModuleGetFunction\0"),
            module_launch_kernel: sym!(lib, b"hipModuleLaunchKernel\0"),
            event_create: sym!(lib, b"hipEventCreate\0"),
            event_record: sym!(lib, b"hipEventRecord\0"),
            event_synchronize: sym!(lib, b"hipEventSynchronize\0"),
            event_elapsed_time: sym!(lib, b"hipEventElapsedTime\0"),
            event_destroy: sym!(lib, b"hipEventDestroy\0"),
            get_error_string: sym!(lib, b"hipGetErrorString\0"),
            _lib: lib,
        })
    }
}

static API: OnceLock<std::result::Result<Api, String>> = OnceLock::new();

fn api() -> Result<&'static Api> {
    API.get_or_init(|| Api::load().map_err(|e| format!("{e:#}")))
        .as_ref()
        .map_err(|e| anyhow::anyhow!("{e}"))
}

/// Whether the HIP runtime library can be loaded (an AMD GPU driver and
/// ROCm or the HIP SDK are installed).
pub fn present() -> bool {
    api().is_ok()
}

fn check(e: Err, what: &str) -> Result<()> {
    if e == 0 {
        return Ok(());
    }
    let msg = api()
        .ok()
        .map(|a| {
            // SAFETY: hipGetErrorString returns a static C string.
            let p = unsafe { (a.get_error_string)(e) };
            if p.is_null() {
                String::new()
            } else {
                // SAFETY: non-null, NUL-terminated, static.
                unsafe { CStr::from_ptr(p) }.to_string_lossy().into_owned()
            }
        })
        .unwrap_or_default();
    bail!("{what}: HIP error {e} {msg}")
}

/// Plain data that can be copied to the device and passed to a kernel by
/// value.
///
/// # Safety
/// The type has a C layout without pointers to host memory.
pub unsafe trait DeviceRepr {}

/// Types for which all-zero bytes are a valid value.
///
/// # Safety
/// All-zero bytes are a valid value of the type.
pub unsafe trait ValidAsZeroBits {}

macro_rules! plain {
    ($($t:ty),*) => {$(
        // SAFETY: primitive numbers.
        unsafe impl DeviceRepr for $t {}
        // SAFETY: zero is a valid number.
        unsafe impl ValidAsZeroBits for $t {}
    )*};
}
plain!(u8, i8, u16, i16, u32, i32, u64, i64, usize, f32, f64);

/// GPU `ordinal` (a HIP device). One per process and device: the device is
/// made current for the calling thread.
pub struct HipContext {
    ordinal: c_int,
    /// The architecture of the code object loaded last (`gfx942`).
    arch: std::sync::Mutex<String>,
}

impl HipContext {
    /// Initialises the runtime and selects GPU `ordinal`.
    pub fn new(ordinal: usize) -> Result<Arc<Self>> {
        let a = api()?;
        // SAFETY: plain runtime calls with valid out-pointers.
        unsafe {
            check((a.init)(0), "hipInit")?;
            let mut n = 0;
            check((a.get_device_count)(&mut n), "hipGetDeviceCount")?;
            ensure!(
                (ordinal as c_int) < n,
                "AMD GPU {ordinal} requested, {n} found"
            );
            check((a.set_device)(ordinal as c_int), "hipSetDevice")?;
        }
        Ok(Arc::new(Self {
            ordinal: ordinal as c_int,
            arch: std::sync::Mutex::new("amdgcn".into()),
        }))
    }

    /// The marketing name of the device (for example "AMD Instinct MI300X").
    pub fn name(&self) -> Result<String> {
        let a = api()?;
        let mut buf = [0 as c_char; 256];
        check(
            // SAFETY: the buffer holds 256 bytes, as passed.
            unsafe { (a.device_get_name)(buf.as_mut_ptr(), 256, self.ordinal) },
            "hipDeviceGetName",
        )?;
        // SAFETY: the runtime writes a NUL-terminated string.
        Ok(unsafe { CStr::from_ptr(buf.as_ptr()) }
            .to_string_lossy()
            .into_owned())
    }

    /// The architecture of the code object that runs on the device
    /// (`gfx942`, `gfx11-generic`, ...).
    pub fn arch(&self) -> String {
        self.arch.lock().map(|a| a.clone()).unwrap_or_default()
    }

    /// Device memory in bytes.
    pub fn total_mem(&self) -> Result<usize> {
        let a = api()?;
        let mut m = 0usize;
        check(
            // SAFETY: valid out-pointer.
            unsafe { (a.device_total_mem)(&mut m, self.ordinal) },
            "hipDeviceTotalMem",
        )?;
        Ok(m)
    }

    /// The null stream of the device: every copy and launch in order.
    pub fn default_stream(self: &Arc<Self>) -> Arc<HipStream> {
        Arc::new(HipStream {
            _ctx: self.clone(),
            raw: std::ptr::null_mut(),
        })
    }

    /// Loads a code object (an AMD GPU ELF built by
    /// `python3 gpu/ptx-kernels/build.py --amd`).
    pub fn load_module(self: &Arc<Self>, image: &[u8]) -> Result<Arc<HipModule>> {
        let a = api()?;
        let mut m: Module = std::ptr::null_mut();
        check(
            // SAFETY: the image stays alive during the call; the runtime copies it.
            unsafe { (a.module_load_data)(&mut m, image.as_ptr().cast()) },
            "hipModuleLoadData",
        )?;
        Ok(Arc::new(HipModule {
            _ctx: self.clone(),
            raw: m,
        }))
    }

    /// A timing event.
    pub fn new_event(&self) -> Result<HipEvent> {
        let a = api()?;
        let mut e: Event = std::ptr::null_mut();
        // SAFETY: valid out-pointer.
        check(unsafe { (a.event_create)(&mut e) }, "hipEventCreate")?;
        Ok(HipEvent { raw: e })
    }
}

/// A loaded code object.
pub struct HipModule {
    _ctx: Arc<HipContext>,
    raw: Module,
}

// SAFETY: module handles may be used from any thread of the process.
unsafe impl Send for HipModule {}
// SAFETY: as above; the runtime serialises its own state.
unsafe impl Sync for HipModule {}

impl Drop for HipModule {
    fn drop(&mut self) {
        if let Ok(a) = api() {
            // SAFETY: the handle came from hipModuleLoadData.
            let _ = unsafe { (a.module_unload)(self.raw) };
        }
    }
}

impl HipModule {
    /// The kernel `name` of the module.
    pub fn load_function(self: &Arc<Self>, name: &str) -> Result<HipFunction> {
        let a = api()?;
        let c = CString::new(name)?;
        let mut f: Function = std::ptr::null_mut();
        check(
            // SAFETY: valid module, C string and out-pointer.
            unsafe { (a.module_get_function)(&mut f, self.raw, c.as_ptr()) },
            "hipModuleGetFunction",
        )
        .with_context(|| format!("kernel {name}"))?;
        Ok(HipFunction {
            _module: self.clone(),
            raw: f,
        })
    }
}

/// A kernel of a loaded module.
#[derive(Clone)]
pub struct HipFunction {
    _module: Arc<HipModule>,
    raw: Function,
}

// SAFETY: function handles may be launched from any thread.
unsafe impl Send for HipFunction {}
// SAFETY: as above.
unsafe impl Sync for HipFunction {}

/// A stream of the device (the null stream).
pub struct HipStream {
    _ctx: Arc<HipContext>,
    raw: Stream,
}

// SAFETY: the null stream is a process-wide handle.
unsafe impl Send for HipStream {}
// SAFETY: as above.
unsafe impl Sync for HipStream {}

/// Device memory of `len` values of `T`.
pub struct HipSlice<T> {
    ptr: u64,
    len: usize,
    _t: PhantomData<T>,
}

// SAFETY: a device address; the data are not on the host.
unsafe impl<T> Send for HipSlice<T> {}
// SAFETY: as above.
unsafe impl<T> Sync for HipSlice<T> {}

impl<T> Drop for HipSlice<T> {
    fn drop(&mut self) {
        if let Ok(a) = api() {
            // SAFETY: the address came from hipMalloc; the null stream
            // orders the free after earlier work.
            let _ = unsafe { (a.free)(self.ptr as *mut c_void) };
        }
    }
}

/// A part of a device slice.
pub struct HipView<'a, T> {
    ptr: u64,
    len: usize,
    _t: PhantomData<&'a T>,
}

/// A mutable part of a device slice.
pub struct HipViewMut<'a, T> {
    ptr: u64,
    len: usize,
    _t: PhantomData<&'a mut T>,
}

/// Device memory with an address and a length (slices and views).
pub trait DeviceSlice<T> {
    /// Device address of the first value.
    fn addr(&self) -> u64;
    /// Number of values.
    fn len(&self) -> usize;
    /// No values.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

impl<T> DeviceSlice<T> for HipSlice<T> {
    fn addr(&self) -> u64 {
        self.ptr
    }
    fn len(&self) -> usize {
        self.len
    }
}
impl<T> DeviceSlice<T> for HipView<'_, T> {
    fn addr(&self) -> u64 {
        self.ptr
    }
    fn len(&self) -> usize {
        self.len
    }
}
impl<T> DeviceSlice<T> for HipViewMut<'_, T> {
    fn addr(&self) -> u64 {
        self.ptr
    }
    fn len(&self) -> usize {
        self.len
    }
}

fn bounds(r: impl RangeBounds<usize>, len: usize) -> (usize, usize) {
    let lo = match r.start_bound() {
        Bound::Included(&i) => i,
        Bound::Excluded(&i) => i + 1,
        Bound::Unbounded => 0,
    };
    let hi = match r.end_bound() {
        Bound::Included(&i) => i + 1,
        Bound::Excluded(&i) => i,
        Bound::Unbounded => len,
    };
    assert!(
        lo <= hi && hi <= len,
        "device slice range {lo}..{hi} of {len}"
    );
    (lo, hi)
}

impl<T> HipSlice<T> {
    /// Number of values.
    pub fn len(&self) -> usize {
        self.len
    }

    /// No values.
    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// The device address (and a unit guard, as `cudarc` returns one).
    pub fn device_ptr(&self, _s: &HipStream) -> (u64, ()) {
        (self.ptr, ())
    }

    /// A view of the values in `r`.
    pub fn slice(&self, r: impl RangeBounds<usize>) -> HipView<'_, T> {
        let (lo, hi) = bounds(r, self.len);
        HipView {
            ptr: self.ptr + (lo * size_of::<T>()) as u64,
            len: hi - lo,
            _t: PhantomData,
        }
    }

    /// A mutable view of the values in `r`.
    pub fn slice_mut(&mut self, r: impl RangeBounds<usize>) -> HipViewMut<'_, T> {
        let (lo, hi) = bounds(r, self.len);
        HipViewMut {
            ptr: self.ptr + (lo * size_of::<T>()) as u64,
            len: hi - lo,
            _t: PhantomData,
        }
    }
}

impl HipStream {
    fn alloc<T>(&self, n: usize) -> Result<HipSlice<T>> {
        let a = api()?;
        let mut p: *mut c_void = std::ptr::null_mut();
        let bytes = (n.max(1) * size_of::<T>()).max(1);
        // SAFETY: valid out-pointer.
        check(unsafe { (a.malloc)(&mut p, bytes) }, "hipMalloc")
            .with_context(|| format!("{bytes} bytes of device memory"))?;
        Ok(HipSlice {
            ptr: p as u64,
            len: n,
            _t: PhantomData,
        })
    }

    /// `n` zeros.
    pub fn alloc_zeros<T: ValidAsZeroBits>(&self, n: usize) -> Result<HipSlice<T>> {
        let s = self.alloc::<T>(n)?;
        let a = api()?;
        check(
            // SAFETY: the allocation holds n values of T (at least one byte).
            unsafe {
                (a.memset_async)(
                    s.ptr as *mut c_void,
                    0,
                    (n * size_of::<T>()).max(1),
                    self.raw,
                )
            },
            "hipMemsetAsync",
        )?;
        Ok(s)
    }

    /// A device copy of `v`.
    pub fn clone_htod<T: DeviceRepr>(&self, v: &[T]) -> Result<HipSlice<T>> {
        let mut s = self.alloc::<T>(v.len())?;
        self.memcpy_htod(v, &mut s)?;
        Ok(s)
    }

    /// Copies `v` into the start of `dst`.
    pub fn memcpy_htod<T: DeviceRepr, D: DeviceSlice<T> + ?Sized>(
        &self,
        v: &[T],
        dst: &mut D,
    ) -> Result<()> {
        ensure!(
            v.len() <= dst.len(),
            "copy of {} values into {}",
            v.len(),
            dst.len()
        );
        if v.is_empty() {
            return Ok(());
        }
        let a = api()?;
        // SAFETY: dst holds at least v.len() values; the copy completes
        // before the synchronisation below, so `v` may be freed after it.
        unsafe {
            check(
                (a.memcpy_async)(
                    dst.addr() as *mut c_void,
                    v.as_ptr().cast(),
                    size_of_val(v),
                    MEMCPY_HOST_TO_DEVICE,
                    self.raw,
                ),
                "hipMemcpyAsync (host to device)",
            )?;
            // a pageable host source: wait, so the caller may drop it
            check((a.stream_synchronize)(self.raw), "hipStreamSynchronize")
        }
    }

    /// The values of `src` on the host.
    pub fn clone_dtoh<T: DeviceRepr, S: DeviceSlice<T> + ?Sized>(&self, src: &S) -> Result<Vec<T>> {
        let n = src.len();
        let mut v: Vec<T> = Vec::with_capacity(n);
        if n == 0 {
            return Ok(v);
        }
        let a = api()?;
        // SAFETY: the vector has capacity n; the copy is complete after the
        // synchronisation, then all n values are initialised.
        unsafe {
            check(
                (a.memcpy_async)(
                    v.as_mut_ptr().cast(),
                    src.addr() as *const c_void,
                    n * size_of::<T>(),
                    MEMCPY_DEVICE_TO_HOST,
                    self.raw,
                ),
                "hipMemcpyAsync (device to host)",
            )?;
            check((a.stream_synchronize)(self.raw), "hipStreamSynchronize")?;
            v.set_len(n);
        }
        Ok(v)
    }

    /// Copies `src` into the start of `dst` on the device.
    pub fn memcpy_dtod<T, S: DeviceSlice<T> + ?Sized, D: DeviceSlice<T> + ?Sized>(
        &self,
        src: &S,
        dst: &mut D,
    ) -> Result<()> {
        ensure!(
            src.len() <= dst.len(),
            "copy of {} values into {}",
            src.len(),
            dst.len()
        );
        if src.is_empty() {
            return Ok(());
        }
        let a = api()?;
        check(
            // SAFETY: both are device allocations of at least src.len() values.
            unsafe {
                (a.memcpy_async)(
                    dst.addr() as *mut c_void,
                    src.addr() as *const c_void,
                    src.len() * size_of::<T>(),
                    MEMCPY_DEVICE_TO_DEVICE,
                    self.raw,
                )
            },
            "hipMemcpyAsync (device to device)",
        )
    }

    /// Waits for all work of the stream.
    pub fn synchronize(&self) -> Result<()> {
        let a = api()?;
        // SAFETY: valid stream handle.
        check(
            unsafe { (a.stream_synchronize)(self.raw) },
            "hipStreamSynchronize",
        )
    }

    /// Starts the argument list of a launch of `f`.
    pub fn launch_builder<'a>(&'a self, f: &'a HipFunction) -> LaunchArgs<'a> {
        LaunchArgs {
            stream: self,
            f,
            args: Vec::new(),
        }
    }
}

/// Grid and block of a launch.
#[derive(Debug, Clone, Copy)]
pub struct LaunchConfig {
    /// Blocks (work-groups) per dimension.
    pub grid_dim: (u32, u32, u32),
    /// Threads (work-items) per block.
    pub block_dim: (u32, u32, u32),
    /// Dynamic shared (LDS) memory in bytes.
    pub shared_mem_bytes: u32,
}

/// The arguments of one kernel launch, each copied as bytes.
pub struct LaunchArgs<'a> {
    stream: &'a HipStream,
    f: &'a HipFunction,
    args: Vec<Box<[u64]>>,
}

fn bytes_of<T>(v: &T) -> Box<[u64]> {
    let n = size_of::<T>().div_ceil(8).max(1);
    let mut b = vec![0u64; n].into_boxed_slice();
    // SAFETY: the box holds at least size_of::<T>() bytes, aligned to 8.
    unsafe {
        std::ptr::copy_nonoverlapping(
            (v as *const T).cast::<u8>(),
            b.as_mut_ptr().cast::<u8>(),
            size_of::<T>(),
        );
    }
    b
}

/// Adds one kernel argument: a value by value, a device slice as its
/// address.
pub trait PushKernelArg<A> {
    /// Appends `a` to the argument list.
    fn arg(&mut self, a: A) -> &mut Self;
}

impl<T: DeviceRepr> PushKernelArg<&T> for LaunchArgs<'_> {
    fn arg(&mut self, a: &T) -> &mut Self {
        self.args.push(bytes_of(a));
        self
    }
}
impl<T> PushKernelArg<&HipSlice<T>> for LaunchArgs<'_> {
    fn arg(&mut self, a: &HipSlice<T>) -> &mut Self {
        self.args.push(bytes_of(&a.ptr));
        self
    }
}
impl<T> PushKernelArg<&mut HipSlice<T>> for LaunchArgs<'_> {
    fn arg(&mut self, a: &mut HipSlice<T>) -> &mut Self {
        self.args.push(bytes_of(&a.ptr));
        self
    }
}
impl<T> PushKernelArg<&HipView<'_, T>> for LaunchArgs<'_> {
    fn arg(&mut self, a: &HipView<'_, T>) -> &mut Self {
        self.args.push(bytes_of(&a.ptr));
        self
    }
}
impl<T> PushKernelArg<&mut HipViewMut<'_, T>> for LaunchArgs<'_> {
    fn arg(&mut self, a: &mut HipViewMut<'_, T>) -> &mut Self {
        self.args.push(bytes_of(&a.ptr));
        self
    }
}

impl LaunchArgs<'_> {
    /// Launches the kernel on the stream.
    ///
    /// # Safety
    /// The argument list matches the kernel's parameters in number, order
    /// and type, and every device address in it is valid for the launch.
    pub unsafe fn launch(&mut self, c: LaunchConfig) -> Result<()> {
        let a = api()?;
        let mut ptrs: Vec<*mut c_void> = self
            .args
            .iter_mut()
            .map(|b| b.as_mut_ptr().cast::<c_void>())
            .collect();
        // SAFETY: the caller guarantees the argument list; the pointers
        // point into `self.args`, alive during the call (the runtime copies
        // the arguments into the kernel argument segment).
        check(
            unsafe {
                (a.module_launch_kernel)(
                    self.f.raw,
                    c.grid_dim.0,
                    c.grid_dim.1,
                    c.grid_dim.2,
                    c.block_dim.0,
                    c.block_dim.1,
                    c.block_dim.2,
                    c.shared_mem_bytes,
                    self.stream.raw,
                    ptrs.as_mut_ptr(),
                    std::ptr::null_mut(),
                )
            },
            "hipModuleLaunchKernel",
        )
    }
}

/// A timing event.
pub struct HipEvent {
    raw: Event,
}

impl Drop for HipEvent {
    fn drop(&mut self) {
        if let Ok(a) = api() {
            // SAFETY: the handle came from hipEventCreate.
            let _ = unsafe { (a.event_destroy)(self.raw) };
        }
    }
}

impl HipEvent {
    /// Records the event on `s`.
    pub fn record(&self, s: &HipStream) -> Result<()> {
        let a = api()?;
        // SAFETY: valid handles.
        check(
            unsafe { (a.event_record)(self.raw, s.raw) },
            "hipEventRecord",
        )
    }

    /// Waits for the event.
    pub fn synchronize(&self) -> Result<()> {
        let a = api()?;
        // SAFETY: valid handle.
        check(
            unsafe { (a.event_synchronize)(self.raw) },
            "hipEventSynchronize",
        )
    }

    /// Milliseconds from this event to `end`.
    pub fn elapsed_ms(&self, end: &HipEvent) -> Result<f32> {
        let a = api()?;
        let mut ms = 0f32;
        check(
            // SAFETY: valid handles and out-pointer.
            unsafe { (a.event_elapsed_time)(&mut ms, self.raw, end.raw) },
            "hipEventElapsedTime",
        )?;
        Ok(ms)
    }
}

/// The default directory of the AMD code objects of
/// `python3 gpu/ptx-kernels/build.py --amd`.
pub const DEFAULT_DIR: &str = "target/amdgcn-amd-amdhsa/release";

/// The code objects to try for `path`: the file itself when it is a code
/// object (`.hsaco`), else every `foehncraft_amdgpu_kernels.*.hsaco` in
/// the directory `path` (or in [`DEFAULT_DIR`] when `path` is the PTX file
/// of the NVIDIA build, the default of the case files), chip-specific
/// objects before the generic ones.
pub fn code_objects(path: &Path) -> Result<Vec<PathBuf>> {
    if path.extension().is_some_and(|e| e == "hsaco") {
        ensure!(
            path.is_file(),
            "AMD code object `{}` not found; build it with python3 gpu/ptx-kernels/build.py --amd",
            path.display()
        );
        return Ok(vec![path.to_path_buf()]);
    }
    let dir = if path.is_dir() {
        path.to_path_buf()
    } else {
        PathBuf::from(DEFAULT_DIR)
    };
    let mut v: Vec<PathBuf> = std::fs::read_dir(&dir)
        .map(|r| {
            r.filter_map(|e| e.ok().map(|e| e.path()))
                .filter(|p| {
                    p.file_name().and_then(|n| n.to_str()).is_some_and(|n| {
                        n.starts_with("foehncraft_amdgpu_kernels.") && n.ends_with(".hsaco")
                    })
                })
                .collect()
        })
        .unwrap_or_default();
    // chip-specific (gfx942) before family-generic (gfx11-generic)
    v.sort_by_key(|p| (p.to_string_lossy().contains("generic"), p.clone()));
    ensure!(
        !v.is_empty(),
        "no AMD code objects (foehncraft_amdgpu_kernels.*.hsaco) in `{}`; build them with \
         python3 gpu/ptx-kernels/build.py --amd",
        dir.display()
    );
    Ok(v)
}

/// Loads the first code object for `path` (see [`code_objects`]) that the
/// GPU accepts; returns the module and the file it came from. A module is
/// loaded once per process and GPU (GPU plan G3: a backend made again, as
/// the flow device of a moving mesh in every step, takes the loaded one);
/// code objects rebuilt while the process runs (other size or time) are
/// loaded anew.
pub fn load_kernels(ctx: &Arc<HipContext>, path: &Path) -> Result<(Arc<HipModule>, PathBuf)> {
    type Key = (c_int, Vec<(PathBuf, u64, Option<std::time::SystemTime>)>);
    static LOADED: std::sync::Mutex<Vec<(Key, Arc<HipModule>, PathBuf)>> =
        std::sync::Mutex::new(Vec::new());
    let files = code_objects(path)?;
    let key: Key = (
        ctx.ordinal,
        files
            .iter()
            .map(|p| {
                let m = std::fs::metadata(p).ok();
                (
                    p.clone(),
                    m.as_ref().map_or(0, |m| m.len()),
                    m.and_then(|m| m.modified().ok()),
                )
            })
            .collect(),
    );
    let mut loaded = LOADED.lock().unwrap_or_else(|e| e.into_inner());
    if let Some((_, m, p)) = loaded.iter().find(|l| l.0 == key) {
        if let Ok(mut a) = ctx.arch.lock() {
            *a = arch_of(p);
        }
        return Ok((m.clone(), p.clone()));
    }
    let mut errors = Vec::new();
    for p in files {
        let image = std::fs::read(&p).with_context(|| format!("reading {}", p.display()))?;
        match ctx.load_module(&image) {
            Ok(m) => {
                if let Ok(mut a) = ctx.arch.lock() {
                    *a = arch_of(&p);
                }
                // (a rebuilt file replaces the module of the old one)
                loaded.retain(|l| !(l.0.0 == key.0 && l.2 == p));
                loaded.push((key, m.clone(), p.clone()));
                return Ok((m, p));
            }
            Err(e) => errors.push(format!("{}: {e:#}", p.display())),
        }
    }
    bail!(
        "no AMD code object fits this GPU; build one for its architecture \
         (python3 gpu/ptx-kernels/build.py --amd gfxNNNN; `rocminfo | grep gfx` names it):\n{}",
        errors.join("\n")
    )
}

/// The architecture in a code-object file name
/// (`foehncraft_amdgpu_kernels.gfx942.hsaco` -> `gfx942`).
pub fn arch_of(p: &Path) -> String {
    p.file_name()
        .and_then(|n| n.to_str())
        .and_then(|n| n.strip_prefix("foehncraft_amdgpu_kernels."))
        .and_then(|n| n.strip_suffix(".hsaco"))
        .unwrap_or("amdgcn")
        .to_string()
}

/// HIPRTC: compiles HIP C++ source for the current GPU (the hand-written
/// reference kernels of gate G1).
pub fn compile(src: &str, name: &str, options: &[&str]) -> Result<Vec<u8>> {
    let lib = open(RTC_LIBS)?;
    type Create = unsafe extern "C" fn(
        *mut Rtc,
        *const c_char,
        *const c_char,
        c_int,
        *const *const c_char,
        *const *const c_char,
    ) -> c_int;
    type Compile = unsafe extern "C" fn(Rtc, c_int, *const *const c_char) -> c_int;
    type Size = unsafe extern "C" fn(Rtc, *mut usize) -> c_int;
    type Get = unsafe extern "C" fn(Rtc, *mut c_char) -> c_int;
    type Destroy = unsafe extern "C" fn(*mut Rtc) -> c_int;
    let create: Create = sym!(lib, b"hiprtcCreateProgram\0");
    let compile: Compile = sym!(lib, b"hiprtcCompileProgram\0");
    let log_size: Size = sym!(lib, b"hiprtcGetProgramLogSize\0");
    let log: Get = sym!(lib, b"hiprtcGetProgramLog\0");
    let code_size: Size = sym!(lib, b"hiprtcGetCodeSize\0");
    let code: Get = sym!(lib, b"hiprtcGetCode\0");
    let destroy: Destroy = sym!(lib, b"hiprtcDestroyProgram\0");
    let src_c = CString::new(src)?;
    let name_c = CString::new(name)?;
    let opts: Vec<CString> = options
        .iter()
        .map(|o| CString::new(*o))
        .collect::<Result<_, _>>()?;
    let opt_ptrs: Vec<*const c_char> = opts.iter().map(|o| o.as_ptr()).collect();
    let mut prog: Rtc = std::ptr::null_mut();
    // SAFETY: the HIPRTC C API with valid C strings and out-pointers; the
    // program is destroyed on every path below.
    unsafe {
        let e = create(
            &mut prog,
            src_c.as_ptr(),
            name_c.as_ptr(),
            0,
            std::ptr::null(),
            std::ptr::null(),
        );
        ensure!(e == 0, "hiprtcCreateProgram: error {e}");
        let e = compile(prog, opt_ptrs.len() as c_int, opt_ptrs.as_ptr());
        if e != 0 {
            let mut n = 0usize;
            log_size(prog, &mut n);
            let mut buf = vec![0u8; n.max(1)];
            log(prog, buf.as_mut_ptr().cast());
            destroy(&mut prog);
            bail!(
                "HIPRTC compilation of {name} failed (error {e}):\n{}",
                String::from_utf8_lossy(&buf)
            );
        }
        let mut n = 0usize;
        code_size(prog, &mut n);
        let mut buf = vec![0u8; n];
        code(prog, buf.as_mut_ptr().cast());
        destroy(&mut prog);
        Ok(buf)
    }
}
