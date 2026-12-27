#!/usr/bin/env python
"""Detect overlapping / clipped text in a matplotlib figure by comparing rendered
text bounding boxes (display coords). Prints offending pairs."""
import itertools
import matplotlib.text as mtext

def text_boxes(fig):
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    items = []
    for t in fig.findobj(mtext.Text):
        if not t.get_visible() or not t.get_text().strip():
            continue
        try:
            bb = t.get_window_extent(renderer=r)
        except Exception:
            continue
        if bb.width <= 0 or bb.height <= 0:
            continue
        items.append((t.get_text().replace('\n', ' | '), bb))
    return items

def check(fig, pad_px=1.0, name=''):
    items = text_boxes(fig)
    W, H = fig.canvas.get_width_height()
    problems = []
    for (a, ba), (b, bb) in itertools.combinations(items, 2):
        ix = min(ba.x1, bb.x1) - max(ba.x0, bb.x0)
        iy = min(ba.y1, bb.y1) - max(ba.y0, bb.y0)
        if ix > pad_px and iy > pad_px:
            problems.append(('OVERLAP', a, b, round(ix, 1), round(iy, 1)))
    for a, ba in items:
        if ba.x0 < -1 or ba.y0 < -1 or ba.x1 > W + 1 or ba.y1 > H + 1:
            problems.append(('CLIPPED', a, '', round(ba.x0, 1), round(ba.y0, 1)))
    print(f'[{name}] {len(items)} text objects, {len(problems)} problems')
    for p in problems:
        print('   ', p)
    return problems
