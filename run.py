import subprocess,sys,json
from pathlib import Path
cells=[];outputs=[]
def md(text):
 cells.append(dict(cell_type='markdown',metadata={},source=[text]))
md('# Exhaust mixing and heat recovery | PCU v8\nRun in Code/ with the packages in requirements.txt. See README.md for data attribution. The raw-data step reads the eight source CSVs from AAU_DIR or Downloads and otherwise downloads and verifies them. Skip measured.py and velocity.py to work from bundled block summaries. Each script runs in a separate Python process.')
for i,(k,title) in enumerate([('analysis','Nominal inputs, routing, perturbations and stability'),('design','Peak loss and exergy'),('pump','Equal heating duty'),('bound','Closed-form screen for any partition'),('measured','Rebuild observations from Zenodo 21262042'),('survey','Persistence of the measured decision'),('velocity','Air speed alignment and flow-share tests'),('retrofit','Fan power, conductance and fixed-design bounds'),('figures','Control volume and rack comparisons'),('verify','Check summary tables')],1):
 md('## '+title)
 code=f'import subprocess, sys\nprint(subprocess.check_output([sys.executable, "{k}.py"],text=True),end="")'
 import contextlib,io
 with contextlib.redirect_stdout(io.StringIO()) as sink:exec(code,{})
 out=sink.getvalue();outputs.append(out)
 cells.append(dict(cell_type='code',source=code.splitlines(True),metadata={},execution_count=i,outputs=[dict(output_type='stream',name='stdout',text=out.splitlines(True))]))
Path('results.txt').write_text('\n'.join(outputs))
Path('PCU_v8.ipynb').write_text(json.dumps(dict(cells=cells,nbformat=4,nbformat_minor=4,metadata=dict(kernelspec=dict(display_name='Python 3',language='python',name='python3'))),indent=1))
