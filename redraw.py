from pathlib import Path
from tempfile import TemporaryDirectory
import shutil,subprocess,sys,os
base=Path(__file__).resolve().parent
target=Path(sys.argv[1] if len(sys.argv)>1 else 'redrawn').resolve()
r=os.environ.get("RSCRIPT","Rscript")
with TemporaryDirectory() as folder:
 root=Path(folder)
 shutil.copytree(base/'outputs',root/'outputs')
 for f in (base/'plot_only').glob('*.csv'):shutil.copyfile(f,root/'outputs'/'IG_pair_v3'/f.name)
 for script,args in [('UC_5fig/figures','1 2 3 4 S1'),('UC_5fig/supp','5'),('Calibration/plot',''),('West/plot',''),('IG_pair_v3/plot','')]:
  subprocess.run([r,'--vanilla','outputs/'+script+'.R',*args.split()],cwd=root,check=True)
 names={'West':'FigS2_West','enrichment':'Fig05_Calibration','Figure5G_audit':'Fig06_IGFBP5_C11orf96'}
 files=[f for f in root.rglob('*') if f.suffix in ['.png','.pdf']]
 if len(files)!=18:raise ValueError(files)
 target.mkdir(exist_ok=False)
 for f in files:shutil.copyfile(f,target/(names.get(f.stem,f.stem)+f.suffix))
 print(target)
