//! Host description for reports.

/// CPU model name, best effort.
pub fn cpu_model() -> String {
    #[cfg(target_os = "linux")]
    if let Some(v) = std::fs::read_to_string("/proc/cpuinfo").ok().and_then(|s| {
        s.lines()
            .find(|l| l.starts_with("model name"))
            .and_then(|l| l.split_once(':'))
            .map(|(_, v)| v.trim().to_string())
    }) {
        return v;
    }
    #[cfg(target_os = "macos")]
    if let Ok(o) = std::process::Command::new("sysctl")
        .args(["-n", "machdep.cpu.brand_string"])
        .output()
    {
        let s = String::from_utf8_lossy(&o.stdout).trim().to_string();
        if !s.is_empty() {
            return s;
        }
    }
    #[cfg(target_os = "windows")]
    if let Ok(s) = std::env::var("PROCESSOR_IDENTIFIER") {
        return s;
    }
    format!("{} CPU", std::env::consts::ARCH)
}

/// Operating system and architecture.
pub fn platform() -> String {
    format!("{}-{}", std::env::consts::OS, std::env::consts::ARCH)
}

/// Logical CPU cores.
pub fn cpu_cores() -> Option<u32> {
    std::thread::available_parallelism()
        .ok()
        .map(|n| n.get() as u32)
}

/// Installed host memory in GiB, best effort.
pub fn host_memory_gib() -> Option<f64> {
    const GIB: f64 = 1024.0 * 1024.0 * 1024.0;
    #[cfg(target_os = "linux")]
    {
        let s = std::fs::read_to_string("/proc/meminfo").ok()?;
        let kb: f64 = s
            .lines()
            .find(|l| l.starts_with("MemTotal:"))?
            .split_whitespace()
            .nth(1)?
            .parse()
            .ok()?;
        return Some(kb * 1024.0 / GIB);
    }
    #[cfg(target_os = "macos")]
    {
        let o = std::process::Command::new("sysctl")
            .args(["-n", "hw.memsize"])
            .output()
            .ok()?;
        let b: f64 = String::from_utf8_lossy(&o.stdout).trim().parse().ok()?;
        return Some(b / GIB);
    }
    #[cfg(target_os = "windows")]
    {
        let o = std::process::Command::new("wmic")
            .args(["computersystem", "get", "TotalPhysicalMemory", "/value"])
            .output()
            .ok()?;
        let t = String::from_utf8_lossy(&o.stdout).into_owned();
        let b: f64 = t
            .lines()
            .find_map(|l| l.trim().strip_prefix("TotalPhysicalMemory="))?
            .trim()
            .parse()
            .ok()?;
        return Some(b / GIB);
    }
    #[allow(unreachable_code)]
    None
}

/// Peak resident memory of this process in GiB (Linux only for now).
pub fn peak_rss_gib() -> Option<f64> {
    #[cfg(target_os = "linux")]
    {
        let s = std::fs::read_to_string("/proc/self/status").ok()?;
        let kb: f64 = s
            .lines()
            .find(|l| l.starts_with("VmHWM:"))?
            .split_whitespace()
            .nth(1)?
            .parse()
            .ok()?;
        return Some(kb / (1024.0 * 1024.0));
    }
    #[allow(unreachable_code)]
    None
}
