@echo off
REM  Command Prompt.  Converts the 150 benchmark ligand PDBs to PDBQT, in place.
cd /d "D:\autodock test\BCHE project (Alzheimers disease)\redock ligands 150\benchmark_ligands"
for %%f in (*.pdb) do python "D:\mgl tools\Lib\site-packages\AutoDockTools\Utilities24\prepare_ligand4.py" -l "%%f" -o "%%~nf.pdbqt"
echo.
echo ---- PDBQT files written:
dir /b *.pdbqt 2>nul | find /c ".pdbqt"
pause
