@echo off
rem ==========================================================================
rem  Builds VL.exe (the GPU version of VortexLab) on Windows.
rem  Needs:  1. NVIDIA CUDA Toolkit   https://developer.nvidia.com/cuda-downloads
rem          2. Visual Studio 2019/2022 (Community or Build Tools) with the
rem             "Desktop development with C++" workload (nvcc uses its compiler)
rem  Then double-click this file, or run it from a terminal in this folder.
rem ==========================================================================
setlocal
cd /d "%~dp0"

where nvcc >nul 2>nul
if errorlevel 1 goto :no_nvcc

where cl >nul 2>nul
if not errorlevel 1 goto :build

rem --- find Visual Studio's C++ compiler and load its environment ---
set "VSWHERE=%ProgramFiles(x86)%\Microsoft Visual Studio\Installer\vswhere.exe"
if not exist "%VSWHERE%" goto :no_vs
set "VSDIR="
for /f "usebackq delims=" %%i in (`"%VSWHERE%" -latest -products * -requires Microsoft.VisualStudio.Component.VC.Tools.x86.x64 -property installationPath`) do set "VSDIR=%%i"
if not defined VSDIR goto :no_vs
call "%VSDIR%\VC\Auxiliary\Build\vcvars64.bat" >nul
where cl >nul 2>nul
if errorlevel 1 goto :no_vs

:build
echo Building VL.exe for the GPU in this computer...
nvcc -O3 -std=c++17 --extended-lambda -arch=native -o VL.exe src\vl.cu -lcufft
if not errorlevel 1 goto :copy_dll
echo.
echo -arch=native did not work (older CUDA?). Trying a generic build...
nvcc -O3 -std=c++17 --extended-lambda -o VL.exe src\vl.cu -lcufft
if errorlevel 1 goto :failed

:copy_dll
rem cuFFT is a DLL: copy it next to VL.exe so VL.exe also runs from other folders
for %%f in ("%CUDA_PATH%\bin\cufft64_*.dll") do copy /y "%%f" . >nul
for %%f in ("%CUDA_PATH%\bin\x64\cufft64_*.dll") do copy /y "%%f" . >nul
del /q VL.exp VL.lib >nul 2>nul
echo.
echo Done. Run VL.exe (double-click for the menu, or "VL.exe --namelist" in a terminal).
goto :end

:no_nvcc
echo nvcc was not found. Install the NVIDIA CUDA Toolkit:
echo   https://developer.nvidia.com/cuda-downloads
echo then open a new terminal (or log out and in) and run build.bat again.
goto :end

:no_vs
echo Visual Studio's C++ compiler was not found. nvcc needs it on Windows.
echo Install "Build Tools for Visual Studio 2022" with "Desktop development with C++":
echo   https://visualstudio.microsoft.com/downloads/
goto :end

:failed
echo.
echo The build failed. See the messages above.

:end
echo.
pause
