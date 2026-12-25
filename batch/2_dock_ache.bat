@echo off
REM  Command Prompt.  AChE 7XN1 docking of the 150-compound benchmark.
REM  Box 26 A, exhaustiveness 32, seed 1 - identical for both enzymes.
REM  Resumable: re-run any time, it skips ligands that already have a log.
cd /d "D:\autodock test\BCHE project (Alzheimers disease)\redock"
if not exist out_ache mkdir out_ache
for %%f in ("D:\autodock test\BCHE project (Alzheimers disease)\redock ligands 150\benchmark_ligands\*.pdbqt") do (
  if not exist "out_ache\%%~nf.log" (
    echo === %%~nf
    "D:\autodock test\vina_1.2.7_win.exe" --receptor "ache_receptor_hid447.pdbqt" --ligand "%%f" --out "out_ache\%%~nf.pdbqt" --center_x 48.324 --center_y -39.995 --center_z -30.076 --size_x 26 --size_y 26 --size_z 26 --exhaustiveness 32 --num_modes 10 --seed 1 > "out_ache\%%~nf.log"
  )
)
echo.
echo ---- DONE AChE 7XN1.  Logs written:
dir /b out_ache\*.log 2>nul | find /c ".log"
pause
