# Page retry chain of the live reader (27 filters), Python port. Needs numpy and Pillow.
# Pixel filters are exact (Uint8ClampedArray = clamp + round-half-even).
# Canvas drawImage resizes are approximated with Pillow: smoothingQuality 'high' ->
# LANCZOS, smoothingEnabled false -> NEAREST. Browsers use their own resampling, so
# the zoomcrop / zoomauto / zooman outputs are not pixel-identical to the page.
import numpy as np
from PIL import Image

def _u8c(a):
    # Uint8ClampedArray store: clamp 0..255, round half to even
    return np.clip(np.rint(a), 0, 255).astype(np.uint8)

def _to_rgba(img):
    return img.convert('RGBA') if isinstance(img, Image.Image) else img

def _arr(img):
    if isinstance(img, Img):
        return img.a
    if isinstance(img, np.ndarray):
        return img
    return np.frombuffer(img.tobytes(), dtype=np.uint8).reshape(img.height, img.width, 4).copy()

class Img:
    __slots__ = ('a',)
    def __init__(self, a):
        self.a = a  # HxWx4 uint8
    @property
    def width(self): return self.a.shape[1]
    @property
    def height(self): return self.a.shape[0]
    def to_pil(self): return Image.fromarray(self.a, 'RGBA')

def lift(img):
    a = _arr(img); h, w = a.shape[:2]
    d = a.reshape(-1, 4).astype(np.float64)
    hist = np.bincount(((d[:, 0]*299 + d[:, 1]*587 + d[:, 2]*114) / 1000).astype(np.int64), minlength=256)
    acc = 0; hi = 255; th = w*h*0.98
    for v in range(256):
        acc += int(hist[v])
        if acc >= th: hi = v; break
    g = 255 / max(30, hi)
    o = a.copy().reshape(-1, 4)
    o[:, :3] = _u8c(np.minimum(255, a.reshape(-1, 4)[:, :3].astype(np.float64) * g))
    o[:, 3] = 255
    return Img(o.reshape(h, w, 4))

def liftdn(img):
    a = _arr(lift(img))
    h, w = a.shape[:2]
    d = a[:, :, :3].astype(np.float64)
    wt = np.array([1, 4, 6, 4, 1], dtype=np.float64)
    tmp = np.zeros((h, w, 3))
    for dx in range(-2, 3):
        xs = np.clip(np.arange(w) + dx, 0, w-1)
        tmp += d[:, xs, :] * wt[dx+2]
    tmp = (tmp / wt.sum()).astype(np.float32).astype(np.float64)  # Float32Array store
    o = np.zeros((h, w, 3))
    for dy in range(-2, 3):
        ys = np.clip(np.arange(h) + dy, 0, h-1)
        o += tmp[ys, :, :] * wt[dy+2]
    o /= wt.sum()
    out = np.dstack([_u8c(o), np.full((h, w), 255, np.uint8)])
    return Img(out)

def _zoomcrop(img, frac, scale):
    # canvas drawImage(smoothing 'high') approximation: LANCZOS
    a = _arr(img); h, w = a.shape[:2]
    s = round(min(w, h) * frac)
    x0 = round((w - s) / 2); y0 = round((h - s) / 2)
    S = round(s * scale)
    pil = Image.fromarray(a[y0:y0+s, x0:x0+s], 'RGBA')
    return Img(np.array(pil.resize((S, S), Image.LANCZOS)))

def zoom(img):
    return _zoomcrop(img, 0.45, 3)

def _unsharp(img, amt):
    a = _arr(img).astype(np.float64); h, w = a.shape[:2]
    d = a[:, :, :3]
    blur = np.zeros_like(d); n = np.zeros((h, w, 1))
    for dy in (-1, 0, 1):
        for dx in (-1, 0, 1):
            ys = slice(max(0, dy), h + min(0, dy)); xs = slice(max(0, dx), w + min(0, dx))
            yt = slice(max(0, -dy), h - max(0, dy)); xt = slice(max(0, -dx), w - max(0, dx))
            blur[yt, xt] += d[ys, xs]; n[yt, xt] += 1
    blur /= n
    o = _u8c(d + amt * (d - blur))
    return Img(np.dstack([o, np.full((h, w), 255, np.uint8)]))

def _edge_grid(a):
    h, w = a.shape[:2]
    gw = max(32, round(w / 8)); gh = max(32, round(h / 8))
    G = np.zeros((gh, gw))
    d = a.astype(np.float64)
    for gy in range(gh):
        for gx in range(gw):
            x = min(w-2, round(gx*w/gw)); y = min(h-2, round(gy*h/gh))
            l1 = .299*d[y, x, 0]+.587*d[y, x, 1]+.114*d[y, x, 2]
            lx = .299*d[y, x+1, 0]+.587*d[y, x+1, 1]+.114*d[y, x+1, 2]
            ly = .299*d[y+1, x, 0]+.587*d[y+1, x, 1]+.114*d[y+1, x, 2]
            G[gy, gx] = np.float32(abs(l1-lx)+abs(l1-ly))
    return G, gw, gh

def _zoomscan(img, cap, mult, smooth):
    a = _arr(img); h, w = a.shape[:2]
    G, gw, gh = _edge_grid(a)
    best = None
    for sOrig in (50, 80, 120, 170):
        sg = max(3, round(sOrig/w*gw))
        for gy in range(0, gh-sg+1, 2):
            for gx in range(0, gw-sg+1, 2):
                s = G[gy:gy+sg, gx:gx+sg].sum()
                norm = s/(sg*sg)
                if best is None or norm > best[0]:
                    best = (norm, gx, gy, sg)
    _, gx, gy, sg = best
    px = gx/gw*w; py = gy/gh*h; ps = sg/gw*w
    m = ps*0.8
    x0 = max(0, round(px-m)); y0 = max(0, round(py-m))
    side = min(min(w-x0, h-y0), round(ps+2*m))
    S = min(cap, round(side*mult))
    pil = Image.fromarray(a[y0:y0+side, x0:x0+side], 'RGBA')
    return pil.resize((S, S), Image.LANCZOS if smooth else Image.NEAREST)

def zoomauto(img):
    # canvas smoothing 'high' approximation: LANCZOS
    return Img(np.array(_unsharp(Img(np.array(_zoomscan(img, 1200, 5, True))), 1.0).a))

def zooman(img):
    # canvas smoothing off: NEAREST (exact)
    return Img(np.array(_zoomscan(img, 1400, 6, False)))

def crplain(img):
    a = _arr(img); h, w = a.shape[:2]
    d = a[:, :, :3].astype(np.float64)
    lum = (d.sum(axis=2) / 3).astype(np.float32).astype(np.float64)
    amp = (d.max(axis=2) - d.min(axis=2)).astype(np.float32).astype(np.float64)
    R = max(4, round(min(w, h)/12))
    bl = np.zeros((h, w))
    for y in range(h):
        s = 0.0
        for x in range(w):
            if x+R < w: s += amp[y, x+R]
            if x-R-1 >= 0: s -= amp[y, x-R-1]
            bl[y, x] = np.float32(s / (min(w-1, x+R) - max(0, x-R-1)))
    tmp = np.zeros((h, w))
    for x in range(w):
        s = 0.0
        for y in range(h):
            if y+R < h: s += bl[y+R, x]
            if y-R-1 >= 0: s -= bl[y-R-1, x]
            tmp[y, x] = np.float32(s / (min(h-1, y+R) - max(0, y-R-1)))
    k = np.minimum(6, np.maximum(1, 90/np.maximum(18, tmp)))
    k = np.where(lum < 190, 1.0, k)
    o = lum[..., None] + (d - lum[..., None]) * k[..., None]
    m2 = o.max(axis=2)
    over = m2 > 255
    o[over] *= (255/m2[over])[..., None]
    return Img(np.dstack([_u8c(o), np.full((h, w), 255, np.uint8)]))

# ===== shared convolution helpers (Float32Array stores, f64 accumulate) =====

def gk(sig):
    r = min(16, int(np.ceil(sig * 3)))
    k = np.zeros(2 * r + 1)
    s = 0.0
    for i in range(-r, r + 1):
        v = float(np.exp(-i * i / (2 * sig * sig)))
        k[i + r] = v
        s += v
    k /= s
    return k.astype(np.float32), r

def cv1(src, W, H, k, r, horiz):
    # src: (H*W*3) float64 view of the f32 array values; JS accumulates f64, stores f32
    out = np.zeros(W * H * 3)
    s3 = src.reshape(H, W, 3)
    o3 = out.reshape(H, W, 3)
    for i in range(-r, r + 1):
        w = float(k[i + r])
        if horiz:
            xs = np.clip(np.arange(W) + i, 0, W - 1)
            o3 += s3[:, xs, :] * w
        else:
            ys = np.clip(np.arange(H) + i, 0, H - 1)
            o3 += s3[ys, :, :] * w
    return out.astype(np.float32)

def gconv(src, W, H, sig):
    k, r = gk(sig)
    return cv1(cv1(src, W, H, k, r, True), W, H, k, r, False)

def toF(img):
    a = _arr(img)
    return a[:, :, :3].reshape(-1).astype(np.float32)

def toImg(f, W, H):
    o = np.clip(f, 0, 255)  # JS: manual clamp, then Uint8ClampedArray rounds half-even
    o = np.rint(o).astype(np.uint8).reshape(H, W, 3)
    return Img(np.dstack([o, np.full((H, W), 255, np.uint8)]))

def unsharpG(img, sig, amt):
    a = _arr(img); H, W = a.shape[:2]
    f = toF(a).astype(np.float64)
    bl = gconv(f, W, H, sig)
    f = f + amt * (f - bl)
    return toImg(f, W, H)

def gs3a2(img): return unsharpG(img, 3, 2)
def deblkS(img): return unsharpG(img, 1.2, 1.5)

def zoomw(img):
    # canvas smoothing 'high' approximation: LANCZOS
    a = _arr(img); h, w = a.shape[:2]
    s = round(min(w, h) * 0.6)
    x0 = round((w - s) / 2); y0 = round((h - s) / 2)
    S = round(s * 2.5)
    pil = Image.fromarray(a[y0:y0+s, x0:x0+s], 'RGBA')
    return Img(np.array(pil.resize((S, S), Image.LANCZOS)))

def saliencyCrop(img, marginFrac):
    a = _arr(img); H, W = a.shape[:2]
    d = a.reshape(-1, 4)
    g = max(1, int(max(W, H) // 200))
    gw = int(np.ceil(W / g)); gh = int(np.ceil(H / g))
    px = np.zeros((gh, gw, 3))
    for y in range(gh):
        for x in range(gw):
            px[y, x] = d[(y * g) * W + x * g][:3]
    med = [np.sort(px[:, :, c].reshape(-1))[len(px.reshape(-1, 3)) >> 1] for c in range(3)]
    out = (np.abs(px - np.array(med)).sum(axis=2) > 90).astype(np.uint8)
    den = np.zeros((gh, gw), np.uint8)
    for y in range(gh):
        for x in range(gw):
            if not out[y, x]: continue
            n = 0
            for dy in (-1, 0, 1):
                for dx in (-1, 0, 1):
                    yy, xx = y + dy, x + dx
                    if 0 <= yy < gh and 0 <= xx < gw and out[yy, xx]: n += 1
            if n >= 3: den[y, x] = 1
    lab = np.full((gh, gw), -1, np.int64)
    sizes = []
    for y in range(gh):
        for x in range(gw):
            if not den[y, x] or lab[y, x] >= 0: continue
            id_ = len(sizes); sz = 0
            st = [(x, y)]; lab[y, x] = id_
            while st:
                cx, cy = st.pop(); sz += 1
                for dx, dy in ((1,0),(-1,0),(0,1),(0,-1)):
                    xx, yy = cx + dx, cy + dy
                    if 0 <= xx < gw and 0 <= yy < gh and den[yy, xx] and lab[yy, xx] < 0:
                        lab[yy, xx] = id_; st.append((xx, yy))
            sizes.append(sz)
    if not sizes: return None
    best = int(np.argmax(sizes))
    if sizes[best] < 16: return None
    ys, xs = np.where(lab == best)
    x0, x1, y0, y1 = xs.min(), xs.max(), ys.min(), ys.max()
    w = (x1 - x0 + 1) * g; h = (y1 - y0 + 1) * g
    mg = round(max(w, h) * marginFrac)
    cx = x0 * g + w / 2; cy = y0 * g + h / 2
    s = max(w, h) + 2 * mg
    sx = max(0, round(cx - s / 2)); sy = max(0, round(cy - s / 2))
    ex = min(W, round(cx + s / 2)); ey = min(H, round(cy + s / 2))
    if (ex - sx) * (ey - sy) > 0.6 * W * H: return None
    return Img(a[sy:ey, sx:ex].copy())

def lrG(img, sig, iters):
    a = _arr(img); H, W = a.shape[:2]
    y = toF(a).astype(np.float64)
    k, r = gk(sig)
    def blur(e):
        return cv1(cv1(e.astype(np.float64), W, H, k, r, True), W, H, k, r, False).astype(np.float64)
    est = y.copy()
    for _ in range(iters):
        c = blur(est)
        ratio = (y / np.maximum(8, c)).astype(np.float32).astype(np.float64)
        cr = blur(ratio)
        est = np.clip(est * cr, 0, 255).astype(np.float32).astype(np.float64)
    return toImg(est, W, H)

def lrLine(img, L, angDeg, iters):
    a = _arr(img); H, W = a.shape[:2]
    y = toF(a).astype(np.float64)
    ang = angDeg * np.pi / 180
    dx, dy = np.cos(ang), np.sin(ang)
    offs = []
    for t in np.arange(-(L - 1) / 2, (L - 1) / 2 + 1):
        ox, oy = round(float(dx * t)), round(float(dy * t))
        if (ox, oy) not in offs: offs.append((ox, oy))
    kw = 1 / len(offs)
    def conv(e):
        e3 = e.reshape(H, W, 3)
        o = np.zeros((H, W, 3))
        for ox, oy in offs:
            xs = np.clip(np.arange(W) + ox, 0, W - 1)
            ys = np.clip(np.arange(H) + oy, 0, H - 1)
            o += e3[np.ix_(ys, xs)]
        return (o * kw).reshape(-1).astype(np.float32).astype(np.float64)
    est = y.copy()
    for _ in range(iters):
        c = conv(est)
        ratio = (y / np.maximum(8, c)).astype(np.float32).astype(np.float64)
        cr = conv(ratio)
        est = np.clip(est * cr, 0, 255).astype(np.float32).astype(np.float64)
    return toImg(est, W, H)

def lr2(img):
    c = saliencyCrop(img, .15) or img
    return lrG(c, 2, 6)

def _ml(img, ang):
    c = saliencyCrop(img, .15) or img
    return lrLine(c, 19, ang, 8)

def ml45(img): return _ml(img, 45)
def ml0(img): return _ml(img, 0)
def ml90(img): return _ml(img, 90)
def ml135(img): return _ml(img, 135)
def ml22(img): return _ml(img, 22)
def ml68(img): return _ml(img, 68)
def ml112(img): return _ml(img, 112)
def ml158(img): return _ml(img, 158)

def estMotionAngle(img):
    a = _arr(img); H, W = a.shape[:2]
    d = a.astype(np.float64)
    g = .299 * d[:, :, 0] + .587 * d[:, :, 1] + .114 * d[:, :, 2]
    E = []
    step = 3; dist = 3
    for t in range(0, 180, step):
        aa = t * np.pi / 180
        fx, fy = np.cos(aa) * dist, np.sin(aa) * dist
        ix, iy = int(np.floor(fx)), int(np.floor(fy))
        ax, ay = fx - ix, fy - iy
        w00 = (1 - ax) * (1 - ay); w10 = ax * (1 - ay); w01 = (1 - ax) * ay; w11 = ax * ay
        y0, y1 = max(0, -iy), min(H - 1, H - 1 - iy)
        x0, x1 = max(0, -ix), min(W - 1, W - 1 - ix)
        base = g[y0:y1, x0:x1]
        qy = y0 + iy; qx = x0 + ix
        q0 = g[qy:qy + (y1 - y0), qx:qx + (x1 - x0)]
        q1 = g[qy:qy + (y1 - y0), qx + 1:qx + 1 + (x1 - x0)]
        q2 = g[qy + 1:qy + 1 + (y1 - y0), qx:qx + (x1 - x0)]
        q3 = g[qy + 1:qy + 1 + (y1 - y0), qx + 1:qx + 1 + (x1 - x0)]
        s = np.abs(base - (q0 * w00 + q1 * w10 + q2 * w01 + q3 * w11)).sum()
        n = (y1 - y0) * (x1 - x0)
        E.append(s / max(1, n))
    h_ = 90 // step
    best = 0; bv = 1e9
    for i in range(len(E)):
        r_ = E[i] / E[(i + h_) % len(E)]
        if r_ < bv: bv = r_; best = i
    global _lastRatio
    _lastRatio = bv
    return best * step

_lastRatio = None

_FFT_CACHE = {}

def _fft_setup(n, inv):
    key = (n, inv)
    if key in _FFT_CACHE: return _FFT_CACHE[key]
    perm = list(range(n))
    j = 0
    for i in range(1, n):
        bit = n >> 1
        while j & bit:
            j ^= bit; bit >>= 1
        j ^= bit
        if i < j:
            perm[i], perm[j] = perm[j], perm[i]
    stages = []
    len_ = 2
    while len_ <= n:
        ang = 2 * np.pi / len_ * (1 if inv else -1)
        wr, wi = np.cos(ang), np.sin(ang)
        half = len_ // 2
        crs = np.empty(half); cis = np.empty(half)
        cr, ci = 1.0, 0.0
        for jj in range(half):
            crs[jj] = cr; cis[jj] = ci
            cr, ci = cr * wr - ci * wi, cr * wi + ci * wr
        stages.append((len_, half, crs, cis))
        len_ <<= 1
    _FFT_CACHE[key] = (np.array(perm), stages)
    return _FFT_CACHE[key]

def fft1(re, im, inv):
    n = len(re)
    perm, stages = _fft_setup(n, inv)
    re[:] = re[perm]; im[:] = im[perm]
    for len_, half, crs, cis in stages:
        re2 = re.reshape(-1, len_); im2 = im.reshape(-1, len_)
        a_re = re2[:, :half]; a_im = im2[:, :half]
        b_re = re2[:, half:]; b_im = im2[:, half:]
        xr = b_re * crs - b_im * cis
        xi = b_re * cis + b_im * crs
        b_re[:] = a_re - xr; b_im[:] = a_im - xi
        a_re += xr; a_im += xi
    if inv:
        re /= n; im /= n

def fft2(re, im, N, inv):
    rr = np.empty(N); ri = np.empty(N)
    for y in range(N):
        rr[:] = re[y*N:y*N+N]; ri[:] = im[y*N:y*N+N]
        fft1(rr, ri, inv)
        re[y*N:y*N+N] = rr; im[y*N:y*N+N] = ri
    for x in range(N):
        rr[:] = re[x::N]; ri[:] = im[x::N]
        fft1(rr, ri, inv)
        re[x::N] = rr; im[x::N] = ri

def wienerLine(img, L, angDeg, nsr):
    a = _arr(img); H, W = a.shape[:2]
    N = 1
    while N < max(W, H): N <<= 1
    ang = angDeg * np.pi / 180
    dx, dy = np.cos(ang), np.sin(ang)
    kr = np.zeros(N * N); ki = np.zeros(N * N)
    tot = 0.0
    t = -(L - 1) / 2
    while t <= (L - 1) / 2 + 1e-9:
        fx, fy = dx * t, dy * t
        x0, y0 = int(np.floor(fx)), int(np.floor(fy))
        ax, ay = fx - x0, fy - y0
        for ux, uy, w in ((0, 0, (1-ax)*(1-ay)), (1, 0, ax*(1-ay)), (0, 1, (1-ax)*ay), (1, 1, ax*ay)):
            kr[(((y0 + uy) % N + N) % N) * N + (((x0 + ux) % N + N) % N)] += w
            tot += w
        t += .25
    kr /= tot
    fft2(kr, ki, N, False)
    out = np.zeros((H, W, 4), np.uint8)
    d = a.astype(np.float64)
    for c in range(3):
        re = np.zeros(N * N); im = np.zeros(N * N)
        for y in range(N):
            xs = np.minimum(W - 1, np.arange(N))
            re[y*N:(y+1)*N] = d[min(H - 1, y), xs, c]
        fft2(re, im, N, False)
        k2 = kr * kr + ki * ki + nsr
        r = re * kr + im * ki
        m = im * kr - re * ki
        re = r / k2; im = m / k2
        fft2(re, im, N, True)
        out[:, :, c] = _u8c(np.clip(re.reshape(N, N)[:H, :W], 0, 255))
    out[:, :, 3] = 255
    return Img(out)

def mlb(img, L, it):
    c = saliencyCrop(img, .15) or img
    return lrLine(c, L, estMotionAngle(c), it)

def mlw(img, L, nsr):
    c = saliencyCrop(img, .15) or img
    return wienerLine(c, L, estMotionAngle(c), nsr)

def mlw19(img): return mlw(img, 19, .003)
def mlw31(img): return mlw(img, 31, .003)
def mlw9(img): return mlw(img, 9, .003)
def mlf19(img): return wienerLine(img, 19, estMotionAngle(img), .003)
def mlf31(img): return wienerLine(img, 31, estMotionAngle(img), .003)
def mlb19(img): return mlb(img, 19, 8)
def mlb31(img): return mlb(img, 31, 8)
def mlb9(img): return mlb(img, 9, 8)
def mlb19b(img): return mlb(img, 19, 16)
def mlb31b(img): return mlb(img, 31, 16)

_mlgState = {}

def mlg(img, L, flags):
    c = saliencyCrop(img, .15) or img
    key = id(img)
    if _mlgState.get('img_key') == key:
        ang = _mlgState['ang']; rt = _mlgState['rt']
    else:
        ang = estMotionAngle(c); rt = _lastRatio
        _mlgState.update(img_key=key, ang=ang, rt=rt)
    if not (rt < 0.72): return None
    flags['calmed10'] = True
    return wienerLine(c, L, ang, .003)

def mlg19(img, flags): return mlg(img, 19, flags)
def mlg31(img, flags): return mlg(img, 31, flags)

def glNorm(img):
    a = _arr(img); H, W = a.shape[:2]
    d = a.astype(np.float64)
    hw = W >> 1; hh = H >> 1; n = hw * hh; K = 10
    ch = []
    for c in range(3):
        ac = np.zeros((hh, hw))
        for y in range(hh):
            for x in range(hw):
                ac[y, x] = (d[2*y, 2*x, c] + d[2*y, 2*x+1, c] + d[2*y+1, 2*x, c] + d[2*y+1, 2*x+1, c]) / 4
        ch.append(ac)
    def sep(ac, op):
        t = np.zeros((hh, hw))
        for y in range(hh):
            for x in range(hw):
                j0, j1 = max(0, x - K), min(hw - 1, x + K)
                t[y, x] = op(ac[y, j0:j1+1])
        r = np.zeros((hh, hw))
        for y in range(hh):
            for x in range(hw):
                j0, j1 = max(0, y - K), min(hh - 1, y + K)
                r[y, x] = op(t[j0:j1+1, x])
        return r
    def blur(ac, sg):
        R = int(np.ceil(sg * 2))
        k = np.array([np.exp(-i*i/(2*sg*sg)) for i in range(-R, R+1)])
        t = np.zeros((hh, hw))
        for y in range(hh):
            for x in range(hw):
                v = 0.0; wt = 0.0
                for j in range(-R, R+1):
                    xx = x + j
                    if 0 <= xx < hw:
                        v += ac[y, xx] * k[j+R]; wt += k[j+R]
                t[y, x] = np.float32(v / wt)
        r = np.zeros((hh, hw))
        for y in range(hh):
            for x in range(hw):
                v = 0.0; wt = 0.0
                for j in range(-R, R+1):
                    yy = y + j
                    if 0 <= yy < hh:
                        v += t[yy, x] * k[j+R]; wt += k[j+R]
                r[y, x] = np.float32(v / wt)
        return r
    lo = [blur(sep(ac, np.min), 7) for ac in ch]
    hi = [blur(sep(ac, np.max), 7) for ac in ch]
    out = np.zeros((H, W, 4), np.uint8)
    for y in range(H):
        fy = min(hh - 1.001, max(0, (y - .5) / 2)); y0 = int(fy); ty = fy - y0
        for x in range(W):
            fx = min(hw - 1.001, max(0, (x - .5) / 2)); x0 = int(fx); tx = fx - x0
            for c in range(3):
                Lc, Hc = lo[c], hi[c]
                l = (Lc[y0, x0]*(1-tx)+Lc[y0, x0+1]*tx)*(1-ty)+(Lc[y0+1, x0]*(1-tx)+Lc[y0+1, x0+1]*tx)*ty
                hg = (Hc[y0, x0]*(1-tx)+Hc[y0, x0+1]*tx)*(1-ty)+(Hc[y0+1, x0]*(1-tx)+Hc[y0+1, x0+1]*tx)*ty
                v = (d[y, x, c] - l) / max(hg - l, 25) * 255
                out[y, x, c] = min(255, max(0, int(np.rint(v))))
            out[y, x, 3] = 255
    return Img(out)

def gln(img): return glNorm(img)

def _glmk(blk, sm, gam):
    def f(img):
        a = _arr(img); H, W = a.shape[:2]
        d = a.astype(np.float64)
        mn = d[:, :, :3].min(axis=2)
        gw = int(np.ceil(W / blk)); gh = int(np.ceil(H / blk))
        bm = np.full((gh, gw), 255.0)
        for y in range(H):
            ky = y // blk
            for x in range(W):
                k = ky * gw + x // blk
                if mn[y, x] < bm.flat[k]: bm.flat[k] = mn[y, x]
        g = bm
        for _ in range(2):
            t = np.zeros((gh, gw))
            for y in range(gh):
                for x in range(gw):
                    y0, y1 = max(0, y-sm), min(gh-1, y+sm)
                    x0, x1 = max(0, x-sm), min(gw-1, x+sm)
                    t[y, x] = np.float32(g[y0:y1+1, x0:x1+1].mean())
            g = t
        o = np.zeros((H, W, 4), np.uint8)
        for y in range(H):
            fy = min(gh - 1, max(0, y / blk - .5)); y0 = int(np.floor(fy))
            y1 = min(gh - 1, y0 + 1); ty = fy - y0
            for x in range(W):
                fx = min(gw - 1, max(0, x / blk - .5)); x0 = int(np.floor(fx))
                x1 = min(gw - 1, x0 + 1); tx = fx - x0
                B = (g[y0, x0]*(1-tx)+g[y0, x1]*tx)*(1-ty)+(g[y1, x0]*(1-tx)+g[y1, x1]*tx)*ty
                Bc = max(0, B - gam); sc = 255 / max(40, 255 - Bc)
                v = (d[y, x, :3] - Bc) * sc
                o[y, x, :3] = _u8c(v)
                o[y, x, 3] = 255
        return Img(o)
    return f

gl1 = _glmk(12, 1, 0)
gl2 = _glmk(8, 1, 8)
gl3 = _glmk(16, 2, 10)
gl4 = _glmk(16, 2, 14)
gl5 = _glmk(20, 2, 10)
gl6 = _glmk(12, 3, 10)
gl7 = _glmk(8, 1, 20)

def llBoost(img):
    a = _arr(img); H, W = a.shape[:2]
    d = a.astype(np.float64); n = W * H
    flat = d.reshape(-1, 4)
    idx = np.arange(0, n, 7)
    s = flat[idx, :3].sum()
    if s / (int(np.ceil(n / 7)) * 3) > 45: return None
    r = int(np.ceil(4.5))
    k = np.array([np.exp(-i*i/(2*1.5*1.5)) for i in range(-r, r+1)])
    k /= k.sum()
    aa = d[:, :, :3].reshape(-1, 3)
    b = np.zeros_like(aa)
    a3 = aa.reshape(H, W, 3); b3 = b.reshape(H, W, 3)
    for i in range(-r, r+1):
        xs = np.clip(np.arange(W) + i, 0, W - 1)
        b3 += a3[:, xs, :] * k[i + r]
    b3 = b3.astype(np.float32).astype(np.float64)  # Float32Array store
    out3 = np.zeros_like(a3)
    for i in range(-r, r+1):
        ys = np.clip(np.arange(H) + i, 0, H - 1)
        out3 += b3[ys, :, :] * k[i + r]
    out3 = out3.astype(np.float32).astype(np.float64)  # Float32Array store
    av = np.clip(np.floor(out3.reshape(-1) + 0.5), 0, 255).astype(np.int64)  # Math.round
    hist = np.bincount(av, minlength=256)
    acc = 0; lo = 0; hi = 255
    tot = n * 3; pl = tot * .02
    for v in range(256):
        acc += int(hist[v])
        if acc >= pl: lo = v; break
    acc = 0
    for v in range(255, -1, -1):
        acc += int(hist[v])
        if acc >= pl: hi = v; break
    if hi - lo < 4: return None
    lut = np.zeros(256)
    for v in range(256):
        t = (v - lo) / (hi - lo)
        t = min(1, max(0, t))
        lut[v] = np.power(t, .6) * 255
    o = np.zeros((H, W, 4), np.uint8)
    ai = np.clip(np.floor(out3 + 0.5), 0, 255).astype(np.int64)  # Math.round
    o[:, :, :3] = _u8c(lut[ai])
    o[:, :, 3] = 255
    return Img(o)

def llb(img): return llBoost(img)

# ===== PrismRoi (exact port) =====

def roi_bbox(img):
    a = _arr(img); H, W = a.shape[:2]
    d = a.reshape(-1, 4)
    g = max(1, int(max(W, H) // 200))
    gw = int(np.ceil(W / g)); gh = int(np.ceil(H / g))
    N = gw * gh
    P = np.zeros((N, 3), np.uint8)
    h0 = np.zeros(256, np.int64); h1 = np.zeros(256, np.int64); h2 = np.zeros(256, np.int64)
    k = 0
    for y in range(gh):
        for x in range(gw):
            i = (y * g) * W + x * g
            av, bv, cv = int(d[i, 0]), int(d[i, 1]), int(d[i, 2])
            P[k] = (av, bv, cv)
            h0[av] += 1; h1[bv] += 1; h2[cv] += 1
            k += 1
    half = N >> 1
    def med(h):
        s = 0
        for v in range(256):
            s += int(h[v])
            if s > half: return v
        return 255
    m0, m1, m2 = med(h0), med(h1), med(h2)
    out = np.zeros(N, np.uint8)
    for kk in range(N):
        if abs(int(P[kk, 0]) - m0) + abs(int(P[kk, 1]) - m1) + abs(int(P[kk, 2]) - m2) > 90:
            out[kk] = 1
    out2 = out.reshape(gh, gw)
    den = np.zeros((gh, gw), np.uint8)
    for y in range(gh):
        for x in range(gw):
            if not out2[y, x]: continue
            n = 0
            for dy in (-1, 0, 1):
                yy = y + dy
                if yy < 0 or yy >= gh: continue
                for dx in (-1, 0, 1):
                    xx = x + dx
                    if 0 <= xx < gw and out2[yy, xx]: n += 1
            if n >= 3: den[y, x] = 1
    lab = np.full((gh, gw), -1, np.int64)
    sizes = []
    for y in range(gh):
        for x in range(gw):
            if not den[y, x] or lab[y, x] >= 0: continue
            id_ = len(sizes); sz = 0
            stk = [y * gw + x]; lab[y, x] = id_
            while stk:
                p = stk.pop()
                cx, cy = p % gw, p // gw
                sz += 1
                if cx + 1 < gw and den[cy, cx + 1] and lab[cy, cx + 1] < 0:
                    lab[cy, cx + 1] = id_; stk.append(p + 1)
                if cx - 1 >= 0 and den[cy, cx - 1] and lab[cy, cx - 1] < 0:
                    lab[cy, cx - 1] = id_; stk.append(p - 1)
                if cy + 1 < gh and den[cy + 1, cx] and lab[cy + 1, cx] < 0:
                    lab[cy + 1, cx] = id_; stk.append(p + gw)
                if cy - 1 >= 0 and den[cy - 1, cx] and lab[cy - 1, cx] < 0:
                    lab[cy - 1, cx] = id_; stk.append(p - gw)
            sizes.append(sz)
    if not sizes: return None
    best = int(np.argmax(sizes))
    if sizes[best] < 16: return None
    ys, xs = np.where(lab == best)
    x0, x1, y0, y1 = int(xs.min()), int(xs.max()), int(ys.min()), int(ys.max())
    w = (x1 - x0 + 1) * g; h = (y1 - y0 + 1) * g
    mg = round(max(w, h) * .25)
    cx = x0 * g + w / 2; cy = y0 * g + h / 2
    s = max(w, h) + 2 * mg
    sx = max(0, round(cx - s / 2)); sy = max(0, round(cy - s / 2))
    ex = min(W, round(cx + s / 2)); ey = min(H, round(cy + s / 2))
    if (ex - sx) * (ey - sy) > 0.4 * W * H: return None
    return (sx, sy, ex - sx, ey - sy)

def crop(img, b):
    a = _arr(img)
    sx, sy, w, h = b
    return Img(a[sy:sy+h, sx:sx+w].copy())

def upNN(img, s):
    a = _arr(img); h, w = a.shape[:2]
    W2 = round(w * s); H2 = round(h * s)
    ys = np.minimum(h - 1, (np.arange(H2) / s).astype(np.int64))
    xs = np.minimum(w - 1, (np.arange(W2) / s).astype(np.int64))
    o = a[np.ix_(ys, xs)].copy()
    o[:, :, 3] = 255
    return Img(o)

# ===== orchestrator (AsyncPrismReader.read) =====

CHAIN0 = ['cenon','llb','zoom','mlg19','mlg31','gl5','gl3','liftdn','crplain','zoomauto',
          'zooman','gl6','gl7','gln','calmedon','gs3a2','deblkS','zoomw','mlw19','mlw31',
          'lr2','veil','ml112','ml45','ml0','ml90','ml135']

def _front_list(a):
    H, W = a.shape[:2]
    D = a.reshape(-1, 4).astype(np.int64)
    hh = np.zeros(256, np.int64); hn = np.zeros(1100, np.int64)
    sm = 0; gxs = 0; gys = 0; sts = 0
    rowL = np.zeros(W * 3, np.int64)
    for y in range(H):
        s_row = D[y*W:(y+1)*W, :3].sum(axis=1)
        rowL[(y % 3) * W:(y % 3) * W + W] = s_row
        hh += np.bincount(np.rint(s_row / 3).astype(np.int64), minlength=256)
        sts += int((D[y*W:(y+1)*W, :3].max(axis=1) - D[y*W:(y+1)*W, :3].min(axis=1)).sum())
        sm += int(s_row.sum())
        if y > 0:
            gxs += int(np.abs(s_row[1:] - rowL[(y % 3) * W:(y % 3) * W + W - 1]).sum())
            gys += int(np.abs(s_row - rowL[((y + 2) % 3) * W:((y + 2) % 3) * W + W]).sum())
        if y > 1:
            c = rowL[((y + 2) % 3) * W:((y + 2) % 3) * W + W]
            l = np.abs(4 * c[1:W-1] - c[0:W-2] - c[2:W]
                       - rowL[((y + 1) % 3) * W + 1:((y + 1) % 3) * W + W - 1]
                       - rowL[(y % 3) * W + 1:(y % 3) * W + W - 1])
            hn += np.bincount(np.minimum(1099, l), minlength=1100)
    N = W * H
    mean = sm / N / 3
    gx = gxs / ((W - 1) * H) / 3
    gy = gys / (W * (H - 1)) / 3
    grad = (gx + gy) / 2
    aniso = max(gx, gy) / (min(gx, gy) + 1e-6)
    c = 0; p98 = 255
    for i in range(256):
        c += int(hh[i])
        if c >= .98 * N: p98 = i; break
    tot = int(hn.sum()); c = 0; nz = 0
    for i in range(1100):
        c += int(hn[i])
        if c >= tot / 2: nz = i / 3; break
    front = []
    if mean < 30 and p98 < 45:
        front = ['llb', 'liftdn'] if nz < 15.2 else ['liftdn', 'llb']
    elif nz > 15:
        front = ['liftdn']
    elif sts / N >= 44 and 228 <= p98 <= 240 and 3 <= nz <= 3.6:
        front = ['calmedon', 'gs3a2', 'lr2']
    elif grad < 1.6 and nz < 3.5:
        front = ['mlg19', 'mlg31', 'gs3a2'] if aniso >= 1.4 else ['calmedon', 'gs3a2', 'mlg31']
    return front

def _flags():
    return {'calmed10': False, 'dd': False, 'pq': False, 'veil': False}

def async_prism_read(img, reader):
    """Port of AsyncPrismReader.read. reader(img_dict, flags) -> result dict or raises.
    Time budgets are not enforced; order and flags are exact.
    cenon sets dd+pq, veil sets veil+pq, calmedon sets calmed10, mlg sets calmed10 on pass."""
    flags = _flags()
    # mix-mode first attempt, budgets not enforced.
    try:
        return reader(img, {'mix': True})
    except Exception as e:
        if 'stopped' in str(e):
            raise
    try:
        return reader(img, flags)
    except Exception as e:
        err = e
    _mlgState.clear()
    a = _arr(img)
    try:
        front = _front_list(a)
    except Exception:
        front = []
    chain = front + [n for n in CHAIN0 if n not in front]
    ok_list = []
    flag_transforms = {
        'calmedon': lambda im, fl: (fl.__setitem__('calmed10', True), im)[1],
        'cenon': lambda im, fl: (fl.__setitem__('dd', True), fl.__setitem__('pq', True), im)[2],
        'veil': lambda im, fl: (fl.__setitem__('veil', True), fl.__setitem__('pq', True), im)[2],
    }
    simple = {'llb': llb, 'zoom': zoom, 'gl5': gl5, 'gl3': gl3, 'liftdn': liftdn,
              'crplain': crplain, 'zoomauto': zoomauto, 'zooman': zooman, 'gl6': gl6,
              'gl7': gl7, 'gln': gln, 'gs3a2': gs3a2, 'deblkS': deblkS, 'zoomw': zoomw,
              'mlw19': mlw19, 'mlw31': mlw31, 'lr2': lr2, 'ml112': ml112, 'ml45': ml45,
              'ml0': ml0, 'ml90': ml90, 'ml135': ml135}
    for nm in chain:
        im2 = None
        try:
            if nm in flag_transforms:
                im2 = flag_transforms[nm](img, flags)
            elif nm in ('mlg19', 'mlg31'):
                im2 = mlg(img, 19 if nm == 'mlg19' else 31, flags)
            else:
                im2 = simple[nm](img)
        except Exception:
            im2 = None
        if im2 is None:
            continue
        if nm not in ('cenon', 'veil'):
            ok_list.append(nm)
        try:
            return reader(im2, flags)
        except Exception:
            if nm == 'cenon':
                flags['dd'] = False; flags['pq'] = False
            if nm == 'veil':
                flags['veil'] = False; flags['pq'] = False
    for nm in ok_list:
        im3 = None
        try:
            if nm in ('mlg19', 'mlg31'):
                im3 = mlg(img, 19 if nm == 'mlg19' else 31, flags)
            else:
                im3 = simple[nm](img)
        except Exception:
            im3 = None
        if im3 is None:
            continue
        try:
            return reader(im3, flags)
        except Exception:
            pass
    raise err
