# Downloads the parts of the NVIDIA CUDA Toolkit that VortexLab needs (compiler, runtime,
# cuFFT; about 270 MB) from NVIDIA's official redistributable archives into one folder.
# No installer and no admin rights. Every archive is checked against NVIDIA's SHA-256 list.
# build.bat runs this when it cannot find nvcc.
#   powershell -ExecutionPolicy Bypass -File src\get_cuda.ps1 [-Dest cuda] [-Version 13.5.1]
param(
  [string]$Dest = (Join-Path (Split-Path $PSScriptRoot -Parent) "cuda"),
  [string]$Version = "13.5.1"
)
$ErrorActionPreference = "Stop"
$ProgressPreference = "SilentlyContinue"   # Windows PowerShell downloads slowly with the progress bar on
[Net.ServicePointManager]::SecurityProtocol = [Net.SecurityProtocolType]::Tls12

$base = "https://developer.download.nvidia.com/compute/cuda/redist/"
$parts = "cuda_nvcc", "cuda_crt", "libnvvm", "cuda_cudart", "cccl", "libcufft"
$plat = "windows-x86_64"

$manifest = Invoke-RestMethod ($base + "redistrib_$Version.json")
$tmp = Join-Path ([IO.Path]::GetTempPath()) ("vl_cuda_" + [Guid]::NewGuid().ToString("N"))
New-Item -ItemType Directory -Force $tmp, $Dest | Out-Null
try {
  $i = 0
  foreach ($name in $parts) {
    $i++
    $e = $manifest.$name.$plat
    if (-not $e) { throw "CUDA $Version has no $name for $plat" }
    $zip = Join-Path $tmp (Split-Path $e.relative_path -Leaf)
    Write-Host ("        ({0}/{1}) " -f $i, $parts.Count) -ForegroundColor White -NoNewline
    Write-Host ("{0,-12} {1,-9} {2,5:N0} MB  " -f $name, $manifest.$name.version, ($e.size / 1MB)) -NoNewline
    Invoke-WebRequest ($base + $e.relative_path) -OutFile $zip -UseBasicParsing
    if ((Get-FileHash $zip -Algorithm SHA256).Hash -ne $e.sha256) { throw "$name failed its SHA-256 check" }
    # each archive holds one top folder (<name>-windows-x86_64-<version>-archive); merge its contents
    $out = Join-Path $tmp $name
    Expand-Archive $zip -DestinationPath $out
    Get-ChildItem (Get-ChildItem $out -Directory)[0].FullName | Copy-Item -Destination $Dest -Recurse -Force
    Remove-Item $zip, $out -Recurse -Force
    Write-Host "ok" -ForegroundColor White
  }
} finally {
  Remove-Item $tmp -Recurse -Force -ErrorAction SilentlyContinue
}
Write-Host "        CUDA $Version is ready in $Dest" -ForegroundColor White
