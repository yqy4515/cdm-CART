"""Redraw verified arrays at journal size; no model dynamics or input changes."""
from pathlib import Path
import sys,json,shutil,re,hashlib,textwrap,argparse,os
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.text import Text
from matplotlib.font_manager import FontProperties,fontManager
from matplotlib.patches import Rectangle
from PIL import Image
BASE=Path(__file__).resolve().parent
ap=argparse.ArgumentParser(description=__doc__)
ap.add_argument('--out',type=Path,required=True,help='New output directory')
ap.add_argument('--language',choices=['en'],default='en')
ap.add_argument('--data',type=Path,default=BASE/'data',help='Verified data tree or a full fresh numerical rerun')
ap.add_argument('--cjk-font',type=Path,help='Required for Chinese outside the supplied macOS default')
a=ap.parse_args();W=a.out.resolve();W.mkdir(parents=True,exist_ok=True)
if any(W.iterdir()):raise SystemExit('Use an empty output directory.')
source=a.data.resolve();out=W/'plot_work';out.mkdir()
for part in ['core','appendices','robustness']:shutil.copytree(source/part,out/part)
(out/'core/figures').mkdir(parents=True,exist_ok=True)
D={}
NAME={'figure_'+str(i).zfill(2):str(i) for i in range(1,7)}
NAME.update(dict(zip(['A1_endpoints','A2_structural_scenarios','A3_structure_map','A4_role_formation','A5_role_shocks','A6_directional_thresholds','A7_definition_sensitivity','S1_repaired_sobol','S2_sobol_convergence','S4_matched_node_audit'],['A'+str(i) for i in range(1,11)])))
CJK='DejaVu Sans'
if a.language!='en':
 font=a.cjk_font or Path('/System/Library/Fonts/STHeiti Light.ttc')
 if not font.exists():raise SystemExit('Pass a locally installed CJK sans-serif font with --cjk-font.')
 fontManager.addfont(str(font));CJK=FontProperties(fname=str(font)).get_name()
FILTER=set(filter(None,os.environ.get('PAPER1_FIGURE_FILTER','').split(',')))
orig=Figure.savefig;LANG='en';manifest={};unknown=set()
def digest(fig):
 h=hashlib.sha256()
 for ax in fig.axes:
  h.update(np.asarray([*ax.get_xlim(),*ax.get_ylim()],float).tobytes())
  for line in ax.lines:
   h.update(np.asarray(line.get_xdata(),float).tobytes());h.update(np.asarray(line.get_ydata(),float).tobytes())
  for collection in ax.collections:
   if collection.get_array() is not None:h.update(np.asarray(collection.get_array()).tobytes())
   h.update(np.asarray(collection.get_offsets()).tobytes())
  for p in ax.patches:
   if isinstance(p,Rectangle):h.update(np.asarray([p.get_x(),p.get_y(),p.get_width(),p.get_height()]).tobytes())
 return h.hexdigest()
def wrap(s,n=24):
 if '$' in s:return s
 return '\n'.join(textwrap.wrap(s,n,break_long_words=False,break_on_hyphens=False))
def export(self,f,*args,**kw):
 stem=Path(f).stem
 if stem not in NAME:return
 key=NAME[stem]
 if FILTER and key not in FILTER:return
 dest=W/'figures'/LANG;dest.mkdir(parents=True,exist_ok=True)
 if hasattr(self,'_paper1_exported'):return
 self._paper1_exported=True;before=digest(self)
 main=[a for a in self.axes if a.get_label()!='<colorbar>']
 # 16-cm two-column journal width; 1890 pixels at 300 dpi.
 height=2.7 if key=='1' else 4.5 if len(main)==3 else 3.75 if key in ['2','A2','A4','A5','A7'] else 3.45
 self.set_size_inches(6.3,height)
 if self._suptitle:self._suptitle.set_text('')
 for j,ax in enumerate(main):
  texts=[ax.title.get_text(),ax._left_title.get_text(),ax._right_title.get_text()]
  panel=next((re.match(r'^([A-D])[. ]',s)[1] for s in texts if re.match(r'^([A-D])[. ]',s)),None)
  if panel is None and len(main)>1:panel=chr(65+j)
  for loc in ['center','left','right']:ax.set_title('',loc=loc)
  if panel:ax.set_title(panel,loc='left',fontsize=9,fontweight='normal')
  for axis,ticks,labels in [('x',ax.get_xticks(),ax.get_xticklabels()),('y',ax.get_yticks(),ax.get_yticklabels())]:
   strings=[t.get_text() for t in labels]
   if LANG=='cn' and any(v in D for v in strings):getattr(ax,'set_'+axis+'ticks')(ticks,labels=[D.get(v,v) for v in strings])
  leg=ax.get_legend()
  if leg:
   leg.set_frame_on(False)
   for t in leg.get_texts():
    s=D.get(t.get_text(),t.get_text()) if LANG=='cn' else t.get_text()
    t.set_text(wrap(s,19) if LANG=='en' and len(main)==3 else s)
  # Redundant top/right plot frames are removed; axes and data ranges are retained.
  ax.spines['top'].set_visible(False);ax.spines['right'].set_visible(False)
 for ax in self.axes:
  if LANG=='cn' and ax.get_label()=='<colorbar>':
   for axis in ['x','y']:
    ticks=getattr(ax,'get_'+axis+'ticks')(); strings=[t.get_text() for t in getattr(ax,'get_'+axis+'ticklabels')()]
    if any(v in D for v in strings):getattr(ax,'set_'+axis+'ticks')(ticks,labels=[D.get(v,v) for v in strings])
 for t in self.findobj(Text):
  s=t.get_text()
  if LANG=='cn':
   s=D.get(s,s);t.set_text(s)
   if re.search(r'[A-Za-z]{2,}',s) and s not in D.values() and not s.startswith('$') and not re.fullmatch(r'[0-9.eE+−\-]+',s):unknown.add(s)
  t.set_fontproperties(FontProperties(family=[CJK,'DejaVu Sans'] if LANG=='cn' else ['DejaVu Sans'],size=8))
 for ax in main:
  ax._left_title.set_fontsize(9)
  if LANG=='en':
   ax.set_xlabel(wrap(ax.get_xlabel(),29 if len(main)<3 else 22))
   ax.set_ylabel(wrap(ax.get_ylabel(),34))
  if ax.get_legend():
   for t in ax.get_legend().get_texts():t.set_fontsize(7 if len(main)==3 else 7.5)
 for ax in self.axes:ax.tick_params(labelsize=7.5)
 if key=='1':
  self.subplots_adjust(left=.015,right=.985,bottom=.03,top=.97)
  for t in self.findobj(Text):t.set_fontsize(7.8)
 else:self.set_layout_engine('constrained',w_pad=.035,h_pad=.035,wspace=.055,hspace=.045)
 # Extra bar differentiation helps color-vision accessibility without altering heights.
 for ax in main:
  for j,container in enumerate(ax.containers):
   if hasattr(container,'patches'):
    for p in container.patches:p.set_hatch(['','///','..'][j%3]);p.set_linewidth(.35)
 # Place dense three-panel legends outside the data region.
 if len(main)==3 or key in ['2','A2','A4','A5','A7']:
  for ax in main:
   leg=ax.get_legend()
   if leg:
    leg.set_loc('lower center');leg.set_bbox_to_anchor((.5,1.08));leg.set_ncols(1)
    for t in leg.get_texts():t.set_fontsize(7)
 # Keep hatching consistent in legend swatches.
 for ax in main:
  leg=ax.get_legend()
  if leg:
   bylabel={c.get_label():c.patches[0].get_hatch() for c in ax.containers if hasattr(c,'patches') and len(c.patches)}
   for h,t in zip(leg.legend_handles,leg.get_texts()):
    label=t.get_text().replace('\n',' ')
    if LANG=='cn':label=next((a for a,b in D.items() if b==label),label)
    if isinstance(h,Rectangle) and label in bylabel:h.set_hatch(bylabel[label])
 from figure_clarity import apply_fixes
 proof=apply_fixes(self,key,LANG,source)
 if key in ['3','6']:
  for t in self.findobj(Text):
   if t.get_text():t.set_fontsize(max(8,t.get_fontsize()))
 self.canvas.draw();after=digest(self)
 assert before==after,(key,'scientific arrays or axis ranges changed')
 for ext in ['png','pdf']:
  orig(self,dest/('Figure_'+key+'.'+ext),dpi=300,facecolor='white',metadata={'CreationDate':None,'ModDate':None} if ext=='pdf' else None)
 im=Image.open(dest/('Figure_'+key+'.png'))
 assert im.width<=2000
 manifest[LANG+'_'+key]={'file':str(dest/('Figure_'+key+'.png')),'pixels':[im.width,im.height],'dpi':im.info['dpi'],'width_cm':16.002,'data_and_axes_sha256':before,'axes':len(main),'clarity_changes':proof,'smallest_text_pt':min(t.get_fontsize() for t in self.findobj(Text) if t.get_text())}
export._paper1_publication=True
Figure.savefig=export
for path in [BASE.parent/'robustness',BASE.parent/'core',BASE.parent]:sys.path.insert(0,str(path))
import make_figures,r_figure_plots,appendices,summarize_results
# Reuse the independently verified definition-sensitivity arrays for this visual-only export.
appendices.sensitivity=lambda dt=.5:(pd.read_csv(source/'appendices/sensitivity_definitions.csv'),pd.read_csv(source/'appendices/sensitivity_trials.csv'))
for LANG in (['en','cn'] if a.language=='both' else [a.language]):
 make_figures.build_figures(out/'core');appendices.run(out/'appendices',out/'core')
 if not FILTER or FILTER&{'A8','A9','A10'}:summarize_results.plot_results(out/'robustness')
if a.language=='both':
 for k in NAME.values():assert manifest['en_'+k]['data_and_axes_sha256']==manifest['cn_'+k]['data_and_axes_sha256'],k
(W/'figure_quality_manifest.json').write_text(json.dumps(manifest,indent=2))
(W/'figure_translation_audit.json').write_text(json.dumps(sorted(unknown),ensure_ascii=False,indent=2))
print('Exported',len(manifest),'PNG/PDF pairs. Untranslated:',sorted(unknown))
