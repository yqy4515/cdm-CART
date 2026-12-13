from pathlib import Path
import subprocess,sys,shutil,json
root=Path(__file__).resolve().parents[1];out=Path(sys.argv[1]).resolve();temp=out/'publication_export'
subprocess.run([sys.executable,str(root/'src/publication/export_figures.py'),'--out',str(temp),'--data',str(out)],check=True)
fig=out/'submission/figures'
for f in fig.iterdir(): f.unlink()
for f in (temp/'figures/en').iterdir():shutil.copy2(f,fig/f.name)
m=json.loads((temp/'figure_quality_manifest.json').read_text())
for k,v in m.items():v['file']='submission/figures/'+Path(v['file']).name
(out/'submission/figure_quality_manifest.json').write_text(json.dumps(m,indent=2))
shutil.rmtree(temp)
