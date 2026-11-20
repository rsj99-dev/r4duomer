# Set up a Rust build environment for R5 DuoMer in the current PowerShell session.
#
#   . .\scripts\dev-env.ps1                 # dot-source so PATH changes persist
#   . .\scripts\dev-env.ps1 -RustupHome D:\rustup
#   . .\scripts\dev-env.ps1 -Msvc           # use the default MSVC toolchain
#
# Why this exists: on Windows the GNU linker (ld.exe) cannot resolve a rustup
# sysroot that lives under a non-ASCII user profile path.  Installing the GNU
# toolchain under an ASCII path and selecting it explicitly avoids that.
param(
    [string]$RustupHome = "D:\rustup",
    [string]$MingwBin = "C:\msys64\mingw64\bin",
    [switch]$Msvc
)

if ($Msvc) {
    Write-Host "[r5duomer] using the default (MSVC) toolchain"
    return
}

if (-not (Test-Path (Join-Path $RustupHome "toolchains"))) {
    Write-Error @"
No rustup home found at '$RustupHome'.
Install a GNU toolchain there first:

  `$env:RUSTUP_HOME = '$RustupHome'
  rustup toolchain install stable-x86_64-pc-windows-gnu --profile minimal
  rustup component add rustfmt clippy
"@
    return
}

$toolchain = Get-ChildItem (Join-Path $RustupHome "toolchains") -Directory |
    Where-Object { $_.Name -like "*-windows-gnu" } |
    Select-Object -First 1
if (-not $toolchain) {
    Write-Error "No *-windows-gnu toolchain under '$RustupHome\toolchains'"
    return
}

$env:RUSTUP_HOME = $RustupHome
$mingw = if (Test-Path $MingwBin) { "$MingwBin;" } else { "" }
$env:PATH = "$($toolchain.FullName)\bin;$mingw$env:PATH"

Write-Host "[r5duomer] RUSTUP_HOME=$env:RUSTUP_HOME"
Write-Host "[r5duomer] toolchain=$($toolchain.Name)"
& cargo --version
