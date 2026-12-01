# Comb Code photo reader entry point: page retry chain (prism_chain) driving the
# reader (prism_reader). Needs numpy and Pillow.
# Flags: calmed10 -> PRISM_CALMED, dd -> PRISM_DD, pq -> PRISM_PQ, veil -> PRISM_VEIL,
# mix -> PRISM_MIX.
import os
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import prism_reader as pr
import prism_chain as pc

def make_reader():
    def reader(img, flags):
        pr.PRISM_CALMED = bool(flags.get('calmed10'))
        pr.PRISM_DD = bool(flags.get('dd'))
        pr.PRISM_PQ = bool(flags.get('pq'))
        pr.PRISM_VEIL = bool(flags.get('veil'))
        pr.PRISM_MIX = bool(flags.get('mix'))
        try:
            a = pc._arr(img)
            h, w = a.shape[:2]
            image = {'width': w, 'height': h, 'data': np.frombuffer(a.tobytes(), dtype=np.uint8)}
            return pr.fastReaderRead(image)
        finally:
            pr.PRISM_CALMED = False
            pr.PRISM_DD = False
            pr.PRISM_PQ = False
            pr.PRISM_VEIL = False
            pr.PRISM_MIX = False
    return reader

def roi_read(img, reader):
    # roiRead: bbox/crop/upNN then worker read; fall back to full frame
    b = None
    try:
        b = pc.roi_bbox(img)
    except Exception:
        pass
    if b:
        try:
            mix = bool(_current_flags[0] and _current_flags[0].get('mix'))
            if mix:
                sx, sy, w, h = b
                dx = sx % 2; dy = sy % 2
                b = (sx - dx, sy - dy, w + dx, h + dy)
            c = pc.crop(img, b)
            m = max(c.width, c.height)
            if m < 400 and not mix:
                c = pc.upNN(c, min(6, 400 / m))
            return reader(c, _current_flags[0])
        except Exception as e:
            if 'stopped' in str(e):
                raise
    return reader(img, _current_flags[0])

_current_flags = [None]

def read(img):
    """Read a Pillow RGBA image or numpy array; returns the result dict or raises."""
    base = make_reader()
    def reader(im2, flags):
        _current_flags[0] = flags
        return roi_read(im2, base)
    return pc.async_prism_read(img, reader)
