"""Print the stored text outputs of selected notebook cells: python nbout.py NB.ipynb idx[:maxchars] ..."""
import json, sys
nb = json.load(open(sys.argv[1]))
for spec in sys.argv[2:]:
    i, _, m = spec.partition(':'); i = int(i); m = int(m or 3000)
    txt = ''
    for o in nb['cells'][i].get('outputs', []):
        if o['output_type'] == 'stream': txt += ''.join(o['text'])
        elif 'data' in o and 'text/plain' in o['data']: txt += ''.join(o['data']['text/plain']) + '\n'
        elif o['output_type'] == 'error': txt += f"ERROR {o['ename']}: {o['evalue']}\n"
    if len(txt) > m: txt = txt[:m // 2] + '\n...[cut]...\n' + txt[-m // 2:]
    print(f'--- cell {i} ---\n{txt}')
