"""Execute supplementary checks and save notebook with captured results."""
import contextlib,io,json
from pathlib import Path
cells=[{'cell_type':'markdown','metadata':{},'source':['# GDELT measurement sensitivity and geographical checks\n','Additional quantitative checks for the three comparison periods.']}]
ns={}
for i,src in enumerate(["from additional_checks import run\nrun()","import pandas as pd\ncols=['analysis','n','wald_F','p_omnibus','holm_across_three_sensitivities']\nprint(pd.read_csv('outputs/digital_measurement_models.csv')[cols].round(5).to_string(index=False))\nprint(pd.read_csv('outputs/digital_measurement_contrasts.csv')[['analysis','contrast','estimate','ci_low','ci_high','p_holm']].round(5).to_string(index=False))"],1):
    buf=io.StringIO()
    with contextlib.redirect_stdout(buf):exec(compile(src,f'<cell {i}>','exec'),ns,ns)
    cells.append({'cell_type':'code','metadata':{},'execution_count':i,'source':src.splitlines(True),'outputs':[{'output_type':'stream','name':'stdout','text':buf.getvalue().splitlines(True)}]})
for i,c in enumerate(cells):c['id']=f'cell-{i+1:02d}'
Path('GDELT_Measurement_Sensitivity.ipynb').write_text(json.dumps({'cells':cells,'metadata':{'kernelspec':{'display_name':'Python 3','language':'python','name':'python3'},'language_info':{'name':'python','version':'3'}},'nbformat':4,'nbformat_minor':5},indent=1))
print('Notebook output saved.')
