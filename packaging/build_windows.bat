@echo off
rem Builds the program, runs the tests and creates the installer in the folder "dist".
rem Double click it, or run it from a terminal. Add "nopause" to close it at the end.
setlocal
cd /d "%~dp0.."

where cmake >nul 2>nul
if errorlevel 1 (
    echo CMake is missing. Install it from https://cmake.org/download and open this file again.
    goto failed
)
if not exist external\imgui\imgui.cpp (
    echo Downloading Dear ImGui...
    git submodule update --init
    if errorlevel 1 goto failed
)

echo.
echo [1/4] Preparing. The first time it downloads GLFW and GLM...
cmake -S . -B build-windows -A x64
if errorlevel 1 (
    echo.
    echo If the message above says that no compiler was found, install Visual Studio Community
    echo with the option "Desktop development with C++": https://visualstudio.microsoft.com/downloads
    goto failed
)
echo.
echo [2/4] Building...
cmake --build build-windows --config Release --target OpenGLGrapher tests tests_mathfield tests_vectors tests_magnetic tests_simulation tests_antenna tests_mesh tests_fem tests_waves tests_line tests_quantum tests_examples --parallel -- /v:minimal /nologo
if errorlevel 1 goto failed
echo.
echo [3/4] Testing...
build-windows\Release\tests.exe
if errorlevel 1 goto failed
build-windows\Release\tests_mathfield.exe
if errorlevel 1 goto failed
build-windows\Release\tests_vectors.exe
if errorlevel 1 goto failed
build-windows\Release\tests_magnetic.exe
if errorlevel 1 goto failed
build-windows\Release\tests_simulation.exe
if errorlevel 1 goto failed
build-windows\Release\tests_antenna.exe
if errorlevel 1 goto failed
build-windows\Release\tests_mesh.exe
if errorlevel 1 goto failed
build-windows\Release\tests_fem.exe
if errorlevel 1 goto failed
build-windows\Release\tests_waves.exe
if errorlevel 1 goto failed
build-windows\Release\tests_line.exe
if errorlevel 1 goto failed
build-windows\Release\tests_quantum.exe
if errorlevel 1 goto failed
build-windows\Release\tests_examples.exe
if errorlevel 1 goto failed

if not exist dist mkdir dist
copy /y build-windows\Release\OpenGLGrapher.exe dist\ >nul
if errorlevel 1 (
    echo Close OpenGL Grapher and try again.
    goto failed
)

echo.
echo [4/4] Creating the installer...
set "ISCC="
for %%p in ("%LOCALAPPDATA%\Programs\Inno Setup 6\ISCC.exe" "%ProgramFiles(x86)%\Inno Setup 6\ISCC.exe" "%ProgramFiles%\Inno Setup 6\ISCC.exe") do if exist %%p set "ISCC=%%~p"
if not defined ISCC (
    echo Inno Setup is not installed, so there is no installer. The program is ready in dist\OpenGLGrapher.exe
    echo To create the installer: https://jrsoftware.org/isdl.php
    goto done
)
"%ISCC%" /Qp packaging\installer.iss
if errorlevel 1 goto failed

:done
echo.
echo Done. The files are in the folder dist.
if /i not "%~1"=="nopause" pause
exit /b 0

:failed
echo.
echo It did not finish.
if /i not "%~1"=="nopause" pause
exit /b 1
