"""Execute a notebook top to bottom IN THIS PROCESS and write the outputs back in place.

Why this exists: `jupyter nbconvert --execute` starts a kernel that needs a local TCP port
or Unix socket, which the Claude Code sandbox blocks. This runner uses an IPython
InteractiveShell directly (no kernel, no sockets). The computation is the same as a normal
run; differences are cosmetic (within a cell, printed text is stored before rich outputs).
Re-executing with Jupyter in the usual way gives the same results.

Usage (from the repo root, with the pixi env on PATH and R_HOME set):
    python review_checks/tools/run_notebook_inprocess.py notebooks/NB_x.ipynb [more.ipynb ...]

Stops at the first cell that raises, leaves the notebook file untouched, and exits with status 1.
"""
import base64
import json
import os
import sys
import time

os.environ.setdefault('MPLBACKEND', 'module://matplotlib_inline.backend_inline')

from IPython.core.interactiveshell import InteractiveShell
from IPython.utils.capture import capture_output


def _clean(data):
    out = {}
    for k, v in data.items():
        if isinstance(v, bytes):
            v = base64.b64encode(v).decode('ascii')
        if isinstance(v, str) and not k.startswith('image/') and k != 'application/json':
            v = v.splitlines(keepends=True)
        out[k] = v
    return out


def run(path):
    path = os.path.abspath(path)
    nb = json.load(open(path))
    here = os.getcwd()
    os.chdir(os.path.dirname(path))
    InteractiveShell.clear_instance()
    shell = InteractiveShell.instance()
    try:
        # a bare InteractiveShell cannot `enable_matplotlib('inline')` (no GUI
        # integration), so wire the inline backend up directly: figures are
        # then published through display() at the end of each cell
        import matplotlib
        matplotlib.use('module://matplotlib_inline.backend_inline')
        from matplotlib_inline import backend_inline
        backend_inline.configure_inline_support(shell, 'inline')
        # `%matplotlib inline` in a notebook ends by calling enable_gui, which a
        # bare shell does not implement; the backend is already set up
        shell.enable_gui = lambda gui=None: None
    except Exception as exc:  # plots are then simply not embedded
        print(f'[runner] inline matplotlib unavailable: {exc!r}')
    count, ok, t0 = 0, True, time.time()
    for idx, cell in enumerate(nb['cells']):
        if cell['cell_type'] != 'code':
            continue
        src = ''.join(cell['source']) if isinstance(cell['source'], list) else cell['source']
        cell['outputs'] = []
        cell['execution_count'] = None
        if not src.strip():
            continue
        if not ok:
            continue
        count += 1
        t1 = time.time()
        with capture_output() as cap:
            res = shell.run_cell(src, store_history=True)
        outs = []
        if cap.stdout:
            outs.append(dict(output_type='stream', name='stdout',
                             text=cap.stdout.splitlines(keepends=True)))
        if cap.stderr:
            outs.append(dict(output_type='stream', name='stderr',
                             text=cap.stderr.splitlines(keepends=True)))
        result_text = None
        if res.result is not None:
            try:
                result_text = shell.display_formatter.format(res.result)[0].get('text/plain')
            except Exception:
                result_text = None
        used_result = False
        for o in cap.outputs:
            data = dict(o.data or {})
            if (not used_result and result_text is not None
                    and data.get('text/plain') == result_text):
                outs.append(dict(output_type='execute_result', execution_count=count,
                                 data=_clean(data), metadata=dict(o.metadata or {})))
                used_result = True
            else:
                outs.append(dict(output_type='display_data', data=_clean(data),
                                 metadata=dict(o.metadata or {})))
        err = res.error_before_exec or res.error_in_exec
        if err is not None:
            outs.append(dict(output_type='error', ename=type(err).__name__,
                             evalue=str(err), traceback=[repr(err)]))
            ok = False
            print(f'[runner] {os.path.basename(path)}: cell {idx} raised {err!r}')
            print((cap.stdout or '')[-3000:])
        cell['outputs'] = outs
        cell['execution_count'] = count
        print(f'[runner] cell {idx} done in {time.time() - t1:.1f}s', flush=True)
    if ok:
        with open(path, 'w') as f:
            json.dump(nb, f, indent=1, ensure_ascii=False)
            f.write('\n')
    else:
        print(f'[runner] {os.path.basename(path)} NOT saved (left as it was)')
    os.chdir(here)
    print(f'[runner] {os.path.basename(path)}: {count} cells, {time.time() - t0:.0f}s, '
          f'{"OK" if ok else "FAILED"}', flush=True)
    return ok


if __name__ == '__main__':
    all_ok = True
    for p in sys.argv[1:]:
        all_ok = run(p) and all_ok
    sys.exit(0 if all_ok else 1)
