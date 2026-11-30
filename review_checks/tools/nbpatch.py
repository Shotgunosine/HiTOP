"""Small helper for scripted notebook edits (used to apply the review fixes without
loading notebook outputs). Usage from Python:

    from nbpatch import NB
    nb = NB('notebooks/X.ipynb')
    nb.sub(cell_index, old, new)      # exact substring replace, must occur exactly once
    nb.set(cell_index, new_source)    # replace the whole cell source
    nb.insert_after(cell_index, source, cell_type='code')
    nb.save()

Cell indices are positions in nb['cells'] (the `[code N]` / `[md N]` markers of the dumps)."""
import json, uuid


class NB:
    def __init__(self, path):
        self.path = path
        self.nb = json.load(open(path))

    def src(self, i):
        s = self.nb['cells'][i]['source']
        return ''.join(s) if isinstance(s, list) else s

    def _put(self, i, text):
        self.nb['cells'][i]['source'] = text.splitlines(keepends=True)

    def sub(self, i, old, new):
        s = self.src(i)
        assert s.count(old) == 1, f'cell {i}: expected exactly one match, found {s.count(old)} for {old[:60]!r}'
        self._put(i, s.replace(old, new))

    def set(self, i, text):
        self._put(i, text)

    def insert_after(self, i, text, cell_type='code'):
        cell = dict(cell_type=cell_type, metadata={}, source=text.splitlines(keepends=True))
        if cell_type == 'code':
            cell.update(execution_count=None, outputs=[])
        if self.nb.get('nbformat_minor', 0) >= 5:
            cell['id'] = uuid.uuid4().hex[:8]
        self.nb['cells'].insert(i + 1, cell)

    def save(self):
        with open(self.path, 'w') as f:
            json.dump(self.nb, f, indent=1, ensure_ascii=False)
            f.write('\n')
