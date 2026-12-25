@echo off
REM  Command Prompt.  BChE 4BDS docking of the 150-compound benchmark.
REM  Box 26 A, exhaustiveness 32, seed 1 - identical for both enzymes.
REM  Resumable: re-run any time, it skips ligands that already have a log.
cd /d "D:\autodock test\BCHE project (Alzheimers disease)\redock"
if not exist out_bche mkdir out_bche
for %%f in ("D:\autodock test\BCHE project (Alzheimers disease)\redock ligands 150\benchmark_ligands\*.pdbqt") do (
  if not exist "out_bche\%%~nf.log" (
    echo === %%~nf
    "D:\autodock test\vina_1.2.7_win.exe" --receptor "receptor_final.pdbqt" --ligand "%%f" --out "out_bche\%%~nf.pdbqt" --center_x 132.994 --center_y 116.014 --center_z 41.214 --size_x 26 --size_y 26 --size_z 26 --exhaustiveness 32 --num_modes 10 --seed 1 > "out_bche\%%~nf.log"
  )
)
echo.
echo ---- DONE BChE 4BDS.  Logs written:
dir /b out_bche\*.log 2>nul | find /c ".log"
pause
