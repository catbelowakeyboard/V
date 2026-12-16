@echo off
rem ==========================================================================
rem  Builds VL.exe (the GPU version of VortexLab) on Windows.
rem    build.bat          build for the GPU in this computer
rem    build.bat dist     build for all recent NVIDIA GPUs and pack
rem                       dist\VortexLab-<version>-windows-x64.zip
rem  Needs:  1. Visual Studio 2019/2022 (Community or Build Tools) with the
rem             "Desktop development with C++" workload (nvcc uses its compiler)
rem          2. the NVIDIA CUDA compiler: if it is not installed, this script
rem             offers to download it (about 270 MB) into the cuda folder here
rem ==========================================================================
setlocal
cd /d "%~dp0"
set "MODE=%~1"

rem --- grayscale styles (Windows 10+ consoles understand ANSI codes) and the logo ---
for /f %%e in ('echo prompt $E^| cmd') do set "E=%%e"
set "C=%E%[97m" & set "G=%E%[1;97m" & set "Y=%E%[37m" & set "R=%E%[7m" & set "D=%E%[90m" & set "B=%E%[1m" & set "N=%E%[0m"
for /f "tokens=2 delims=:." %%c in ('chcp') do set "OLDCP=%%c"
chcp 65001 >nul
type "%~dp0src\banner.txt"
echo.

rem --- 1. CUDA: the local cuda folder first, then an installed toolkit, else download ---
<nul set /p "=%C%  [1/3]%N% CUDA compiler ......... "
if exist "%~dp0cuda\bin\nvcc.exe" goto :local_cuda
where nvcc >nul 2>nul
if not errorlevel 1 (echo %G%found%N% %D%^(installed toolkit^)%N%& goto :find_cl)
echo %Y%not found%N%
echo.
echo         nvcc (the NVIDIA CUDA compiler) is needed to build VL.exe.
choice /m "        Download it now from NVIDIA into %~dp0cuda (about 270 MB)"
if errorlevel 2 goto :no_nvcc
echo.
powershell -NoProfile -ExecutionPolicy Bypass -File "%~dp0src\get_cuda.ps1"
if errorlevel 1 goto :no_nvcc
<nul set /p "=%C%  [1/3]%N% CUDA compiler ......... "
:local_cuda
set "CUDA_PATH=%~dp0cuda"
set "PATH=%~dp0cuda\bin;%PATH%"
echo %G%found%N% %D%^(%~dp0cuda^)%N%

:find_cl
<nul set /p "=%C%  [2/3]%N% C++ compiler .......... "
where cl >nul 2>nul
if not errorlevel 1 (echo %G%found%N% %D%^(already set up^)%N%& goto :build)

rem --- find Visual Studio's C++ compiler and load its environment ---
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
if not exist "%VSWHERE%" goto :no_vs
set "VSDIR="
for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSDIR=%%i"
if not defined VSDIR goto :no_vs
rem vcvars64.bat calls vswhere by name, so put it on PATH
set "PATH=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer;%PATH%"
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul
where cl >nul 2>nul
if errorlevel 1 goto :no_vs
echo %G%found%N% %D%^(%VSDIR%^)%N%

:build
set "NVFLAGS=-O3 -std=c++17 --extended-lambda -Xcompiler /openmp -o VL.exe src\vl.cu -lcufft"
if /i "%MODE%"=="dist" goto :build_dist
echo %C%  [3/3]%N% Compiling VL.exe ...... %D%for the GPU in this computer (about a minute)%N%
echo %D%
nvcc %NVFLAGS% -arch=native
set "RC=%errorlevel%"
echo %N%
if "%RC%"=="0" goto :copy_dll
echo %Y%        -arch=native did not work (no GPU visible?). Building for all recent GPUs instead...%N%

:build_dist
rem Turing (RTX 20) .. Blackwell (RTX 50) as machine code, plus PTX so newer GPUs can run it too
echo %C%  [3/3]%N% Compiling VL.exe ...... %D%for all recent NVIDIA GPUs (a few minutes)%N%
echo %D%
nvcc %NVFLAGS% -gencode arch=compute_75,code=sm_75 -gencode arch=compute_80,code=sm_80 -gencode arch=compute_86,code=sm_86 -gencode arch=compute_89,code=sm_89 -gencode arch=compute_90,code=sm_90 -gencode arch=compute_100,code=sm_100 -gencode arch=compute_120,code=sm_120 -gencode arch=compute_120,code=compute_120
set "RC=%errorlevel%"
echo %N%
if not "%RC%"=="0" goto :failed

:copy_dll
rem cuFFT is a DLL: copy it next to VL.exe so VL.exe also runs from other folders
for %%f in ("%CUDA_PATH%\bin\cufft64_*.dll") do copy /y "%%f" . >nul
for %%f in ("%CUDA_PATH%\bin\x64\cufft64_*.dll") do copy /y "%%f" . >nul
del /q VL.exp VL.lib >nul 2>nul
if /i "%MODE%"=="dist" goto :pack
echo %G%%B%  Done.%N% Run %B%VL.exe%N% (double-click for the menu, or "VL.exe --namelist" in a terminal).
goto :end

:pack
set "VER="
for /f tokens^=2^ delims^=^" %%v in ('findstr /c:"VL_VERSION = " src\vl.cu') do set "VER=%%v"
if not exist dist mkdir dist
set "ZIP=dist\VortexLab-%VER%-windows-x64.zip"
if exist "%ZIP%" del /q "%ZIP%"
powershell -NoProfile -Command "Compress-Archive -Path VL.exe, (Get-ChildItem cufft64_*.dll), namelist.input, README.md -DestinationPath '%ZIP%'"
if errorlevel 1 goto :failed
echo %G%%B%  Done:%N% %B%%ZIP%%N%
goto :end

:no_nvcc
echo.
echo %R%  No CUDA compiler.%N% Run build.bat again to download it, or install the CUDA Toolkit:
echo     https://developer.nvidia.com/cuda-downloads
set "MODE=failed"
goto :end

:no_vs
echo %R%not found%N%
echo.
echo   Visual Studio's C++ compiler is needed: nvcc uses it on Windows.
echo   Install "Build Tools for Visual Studio 2022" with "Desktop development with C++":
echo     https://visualstudio.microsoft.com/downloads/
set "MODE=failed"
goto :end

:failed
echo %R%%B%  The build failed.%N% See the messages above.
set "MODE=failed"

:end
echo.
if defined OLDCP chcp %OLDCP% >nul
if "%~1"=="" pause
if /i "%MODE%"=="failed" exit /b 1
