
@echo off
title FLAG_SRC 44100

REM go to the directory of the bat file
cd /d "%~dp0"

:again
if "%~1" == "" goto done

flag_resampler.exe -i "%~1" -o "%~1".44100.f64.wav -r 44100 -f f64 --overwrite

shift
goto again

:done
pause
exit


