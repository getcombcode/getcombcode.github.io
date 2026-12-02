#!/usr/bin/env python3
"""Pulls real numbers from GA4, YouTube, TikTok, Instagram into data.json.
Run daily (cron). Platforms without credentials are marked not_connected, never faked.
Env: YT_API_KEY (YouTube) G_CLIENT_ID G_CLIENT_SECRET G_REFRESH_TOKEN GA_PROPERTY_ID
     TIKTOK_ACCESS_TOKEN   IG_USER_ID IG_ACCESS_TOKEN
"""
import os, json, datetime as dt, urllib.request, urllib.parse
E = os.environ.get
today = dt.date.today()
DAYS = 30
dates = [(today - dt.timedelta(days=i)).isoformat() for i in range(DAYS - 1, -1, -1)]

def http(url, data=None, headers=None, method=None):
    req = urllib.request.Request(url, data=data, headers=headers or {}, method=method)
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read())

def google_token(var="G_REFRESH_TOKEN"):
    d = urllib.parse.urlencode({"client_id": E("G_CLIENT_ID"), "client_secret": E("G_CLIENT_SECRET"),
        "refresh_token": E(var), "grant_type": "refresh_token"}).encode()
    return http("https://oauth2.googleapis.com/token", d)["access_token"]

def blank(status="not_connected", note=""):
    return {"status": status, "note": note, "dates": dates, "series": {}, "totals": {}, "items": []}

def fill(rows, key_idx, names):
    m = {r[0]: r[1:] for r in rows}
    return {n: [m.get(d, [0] * len(names))[i] for d in dates] for i, n in enumerate(names)}

def ga4(tok):
    pid = E("GA_PROPERTY_ID")
    h = {"Authorization": "Bearer " + tok, "Content-Type": "application/json"}
    u = f"https://analyticsdata.googleapis.com/v1beta/properties/{pid}:runReport"
    rng = [{"startDate": f"{DAYS}daysAgo", "endDate": "today"}]
    r = http(u, json.dumps({"dateRanges": rng, "dimensions": [{"name": "date"}],
        "metrics": [{"name": n} for n in ("screenPageViews", "activeUsers", "sessions", "engagementRate")]}).encode(), h)
    rows = [[f"{x['dimensionValues'][0]['value'][:4]}-{x['dimensionValues'][0]['value'][4:6]}-{x['dimensionValues'][0]['value'][6:]}"]
            + [float(v["value"]) for v in x["metricValues"]] for x in r.get("rows", [])]
    s = fill(rows, 0, ["views", "users", "sessions", "engagement_rate"])
    p = http(u, json.dumps({"dateRanges": rng, "dimensions": [{"name": "pagePath"}],
        "metrics": [{"name": "screenPageViews"}], "limit": 10,
        "orderBys": [{"metric": {"metricName": "screenPageViews"}, "desc": True}]}).encode(), h)
    c = http(u, json.dumps({"dateRanges": rng, "dimensions": [{"name": "country"}],
        "metrics": [{"name": "activeUsers"}], "limit": 5,
        "orderBys": [{"metric": {"metricName": "activeUsers"}, "desc": True}]}).encode(), h)
    o = blank("ok"); o["series"] = s
    o["totals"] = {"Page views": sum(s["views"]), "Users (daily sum)": sum(s["users"]), "Sessions": sum(s["sessions"])}
    o["items"] = [{"title": x["dimensionValues"][0]["value"], "views": int(x["metricValues"][0]["value"])} for x in p.get("rows", [])]
    def brk(dim, metric, limit, order_dim=False):
        body = {"dateRanges": rng, "dimensions": [{"name": dim}], "metrics": [{"name": metric}], "limit": limit}
        if order_dim: body["orderBys"] = [{"dimension": {"dimensionName": dim}}]
        else: body["orderBys"] = [{"metric": {"metricName": metric}, "desc": True}]
        try:
            rr = http(u, json.dumps(body).encode(), h)
            return [[x["dimensionValues"][0]["value"], int(float(x["metricValues"][0]["value"]))] for x in rr.get("rows", [])]
        except Exception: return []
    ex = {"Top countries (users)": [[x["dimensionValues"][0]["value"], int(x["metricValues"][0]["value"])] for x in c.get("rows", [])]}
    for t, d, m, n, od in (("Top cities (users)", "city", "activeUsers", 8, False),
            ("Traffic source / medium (sessions)", "sessionSourceMedium", "sessions", 8, False),
            ("Device (users)", "deviceCategory", "activeUsers", 5, False),
            ("Page views by hour of day (property time zone)", "hour", "screenPageViews", 24, True)):
        r2 = brk(d, m, n, od)
        if r2: ex[t] = r2
    try:
        hh = http(u, json.dumps({"dateRanges": [{"startDate": "3daysAgo", "endDate": "today"}], "dimensions": [{"name": "dateHour"}],
            "metrics": [{"name": "screenPageViews"}], "orderBys": [{"dimension": {"dimensionName": "dateHour"}}], "limit": 100}).encode(), h)
        o["hourly"] = [[x["dimensionValues"][0]["value"], int(x["metricValues"][0]["value"])] for x in hh.get("rows", [])]
    except Exception: o["hourly"] = []
    o["extra"] = ex
    return o

def youtube(tok):
    key = E("YT_API_KEY"); cid = E("YT_CHANNEL_ID", "UCf5rGKSwUw5yEqOOmmPYbeg")
    g = lambda u: http(u + "&key=" + key)
    ch = g(f"https://www.googleapis.com/youtube/v3/channels?part=statistics,contentDetails&id={cid}")["items"][0]
    up = ch["contentDetails"]["relatedPlaylists"]["uploads"]
    pl = g(f"https://www.googleapis.com/youtube/v3/playlistItems?part=contentDetails&maxResults=50&playlistId={up}")
    ids = ",".join(i["contentDetails"]["videoId"] for i in pl.get("items", []))
    items = []
    if ids:
        v = g(f"https://www.googleapis.com/youtube/v3/videos?part=snippet,statistics&id={ids}")
        for x in v["items"]:
            st = x["statistics"]
            items.append({"title": x["snippet"]["title"], "url": "https://youtube.com/watch?v=" + x["id"],
                "date": x["snippet"]["publishedAt"][:10], "views": int(st.get("viewCount", 0)),
                "likes": int(st.get("likeCount", 0)), "comments": int(st.get("commentCount", 0)), "shares": 0})
    o = blank("ok"); o["items"] = items
    # per-video sums only: channel viewCount still counts deleted videos
    o["totals"] = {"Total views": sum(i["views"] for i in items), "Videos": int(ch["statistics"].get("videoCount", 0)),
        "Subscribers": int(ch["statistics"].get("subscriberCount", 0))}
    o["note"] = "Public stats via YouTube Data API; daily lines come from daily snapshots."
    return o

def yt_analytics(tok):
    """Deep YouTube numbers (countries, ages, watch time) from the YouTube Analytics API. Owner OAuth required."""
    out = {"status": "ok", "errors": []}
    try:
        ti = http("https://oauth2.googleapis.com/tokeninfo?access_token=" + urllib.parse.quote(tok))
        out["scopes"] = [x.rsplit("/", 1)[-1] for x in ti.get("scope", "").split()]
    except Exception as e:
        out["scopes"] = []
    print("yt token scopes:", out["scopes"])
    h = {"Authorization": "Bearer " + tok}
    def q(dims, metrics, extra=""):
        u = ("https://youtubeanalytics.googleapis.com/v2/reports?ids=channel==MINE&startDate=2020-01-01&endDate=" + today.isoformat()
             + "&metrics=" + metrics + (("&dimensions=" + dims) if dims else "") + extra)
        try:
            return http(u, headers=h)
        except urllib.error.HTTPError as e:
            msg = e.read().decode("utf-8", "ignore")[:300]
            out["errors"].append(f"{dims or 'totals'}: HTTP {e.code} {msg}")
            print("yt analytics error", dims or "totals", e.code, msg)
            return None
    r = q("", "views,estimatedMinutesWatched,averageViewDuration,subscribersGained,subscribersLost,likes,comments,shares")
    if r and r.get("rows"):
        names = [c["name"] for c in r["columnHeaders"]]
        out["totals"] = dict(zip(names, r["rows"][0]))
    r = q("country", "views,estimatedMinutesWatched", "&sort=-views&maxResults=10")
    if r: out["countries"] = [[x[0], x[1], x[2]] for x in r.get("rows", [])]
    r = q("ageGroup,gender", "viewerPercentage")
    if r: out["demographics"] = [[x[0], x[1], x[2]] for x in r.get("rows", [])]
    r = q("day", "views,estimatedMinutesWatched,subscribersGained", "&sort=day")
    if r: out["daily"] = [[x[0], x[1], x[2], x[3]] for x in r.get("rows", [])]
    r = q("insightTrafficSourceType", "views", "&sort=-views")
    if r: out["traffic_sources"] = [[x[0], x[1]] for x in r.get("rows", [])]
    if out["errors"] and not any(k in out for k in ("totals", "countries", "demographics", "daily")):
        out["status"] = "error"
    return out

def tiktok():
    h = {"Authorization": "Bearer " + E("TIKTOK_ACCESS_TOKEN"), "Content-Type": "application/json"}
    f = "id,title,create_time,view_count,like_count,comment_count,share_count,share_url"
    r = http("https://open.tiktokapis.com/v2/video/list/?fields=" + f, json.dumps({"max_count": 20}).encode(), h, "POST")
    items = [{"title": v.get("title", ""), "url": v.get("share_url"), "date": dt.date.fromtimestamp(v["create_time"]).isoformat(),
        "views": v.get("view_count", 0), "likes": v.get("like_count", 0), "comments": v.get("comment_count", 0),
        "shares": v.get("share_count", 0)} for v in r["data"].get("videos", [])]
    o = blank("ok", "TikTok only gives running totals per video. Daily lines are built from our own daily snapshots."); o["items"] = items
    o["totals"] = {k.title(): sum(i[k] for i in items) for k in ("views", "likes", "comments", "shares")}
    try:
        u = http("https://open.tiktokapis.com/v2/user/info/?fields=follower_count", headers=h)
        o["totals"]["Followers"] = u["data"]["user"]["follower_count"]
    except Exception:
        pass
    return o

def instagram():
    t, uid = E("IG_ACCESS_TOKEN"), E("IG_USER_ID")
    g = "https://graph.facebook.com/v21.0/"
    acc = http(f"{g}{uid}?fields=followers_count,media_count&access_token={t}")
    m = http(f"{g}{uid}/media?fields=id,caption,permalink,timestamp,like_count,comments_count&limit=20&access_token={t}")
    items = []
    for x in m.get("data", []):
        it = {"title": (x.get("caption") or "")[:70], "url": x.get("permalink"), "date": x["timestamp"][:10],
              "likes": x.get("like_count", 0), "comments": x.get("comments_count", 0), "views": 0, "shares": 0}
        try:
            ins = http(f"{g}{x['id']}/insights?metric=views,shares&access_token={t}")
            for d in ins["data"]:
                it[d["name"]] = d["values"][0]["value"]
        except Exception:
            pass
        items.append(it)
    o = blank("ok", "Instagram only gives running totals per post. Daily lines are built from our own daily snapshots."); o["items"] = items
    o["totals"] = {k.title(): sum(i[k] for i in items) for k in ("views", "likes", "comments", "shares")}
    o["totals"]["Followers"] = acc.get("followers_count", 0)
    return o

def run(fn, ok, note, *a):
    if not ok: return blank("not_connected", note)
    try: return fn(*a)
    except Exception as e: return blank("error", f"{type(e).__name__}: {e}")

g_ok = all(E(k) for k in ("G_CLIENT_ID", "G_CLIENT_SECRET", "G_REFRESH_TOKEN"))
tok = google_token() if g_ok else None
ga_var = "GA_REFRESH_TOKEN" if E("GA_REFRESH_TOKEN") else "G_REFRESH_TOKEN"
try: ga_tok = google_token(ga_var) if g_ok else None
except Exception: ga_tok = None
P = {
 "site": run(ga4, g_ok and E("GA_PROPERTY_ID"), "Needs Google login and GA4 property id (and the GA tag on the site).", ga_tok),
 "youtube": run(youtube, E("YT_API_KEY"), "Needs Google login for the @combcode channel.", tok),
 "tiktok": run(tiktok, E("TIKTOK_ACCESS_TOKEN"), "Needs a TikTok developer app and login (Display API)."),
 "instagram": run(instagram, E("IG_ACCESS_TOKEN") and E("IG_USER_ID"), "Needs Instagram professional account linked to a Facebook app."),
}
# daily snapshots -> day-by-day lines for TikTok / Instagram
hp = os.path.join(os.path.dirname(os.path.abspath(__file__)), "history.json")
INGEST = os.environ.get("STATS_INGEST_URL", "").rstrip("/")
ITOK = os.environ.get("STATS_INGEST_TOKEN", "")
def _ingest(method, key, body=None):
    req = urllib.request.Request(INGEST + "/" + key, data=body, method=method, headers={"Authorization": "Bearer " + ITOK.strip(), "User-Agent": "combcode-stats/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return r.read()
# Deep analytics only on the half-hourly run or a manual run; otherwise carry the last result forward.
FULL = E("GITHUB_EVENT_NAME") == "workflow_dispatch" or dt.datetime.utcnow().minute % 30 < 5
if g_ok and P["youtube"]["status"] == "ok":
    if FULL:
        try: P["youtube"]["analytics"] = yt_analytics(tok)
        except Exception as e: P["youtube"]["analytics"] = {"status": "error", "errors": [f"{type(e).__name__}: {e}"]}
    else:
        try:
            prev = json.loads(_ingest("GET", "data") or b"{}") if os.environ.get("STATS_INGEST_URL") else {}
            a = prev.get("platforms", {}).get("youtube", {}).get("analytics")
            if a: P["youtube"]["analytics"] = a
        except Exception: pass
if INGEST:
    hist = json.loads(_ingest("GET", "history") or b"{}")
else:
    hist = json.load(open(hp)) if os.path.exists(hp) else {}
for k in ("youtube", "tiktok", "instagram"):
    if P[k]["status"] != "ok": continue
    hist.setdefault(k, {})[today.isoformat()] = {n: sum(i[n] for i in P[k]["items"]) for n in ("views", "likes", "comments", "shares")}
    # timestamped point per run (every check); recent 7 days kept in full, older days keep their last point
    now = dt.datetime.now(dt.timezone.utc)
    pts = hist.setdefault("_ts", {}).setdefault(k, [])
    cur = hist[k][today.isoformat()]
    pts.append([now.isoformat(timespec="seconds"), cur["views"], cur["likes"], cur["comments"], cur["shares"]])
    cut = (now - dt.timedelta(days=7)).isoformat()
    old, new, byday = [p for p in pts if p[0] < cut], [p for p in pts if p[0] >= cut], {}
    for p in old: byday[p[0][:10]] = p
    hist["_ts"][k] = sorted(byday.values()) + new
    ser = {n: [] for n in ("views", "likes", "comments", "shares")}
    for i, d in enumerate(dates):
        prev = (dt.date.fromisoformat(d) - dt.timedelta(days=1)).isoformat()
        for n in ser:
            a, b = hist[k].get(d), hist[k].get(prev)
            ser[n].append(max(a[n] - b[n], 0) if a and b else None)
    P[k]["series"] = ser
json.dump(hist, open(hp, "w"))
json.dump({"generated_at": dt.datetime.now().isoformat(timespec="seconds"), "platforms": P, "history": hist},
          open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data.json"), "w"), indent=1)
open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data.js"), "w").write("window.DATA=" + open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data.json")).read() + ";")
if INGEST:
    _ingest("PUT", "history", json.dumps(hist).encode())
    _ingest("PUT", "data", open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "data.json"), "rb").read())
print({k: v["status"] + " " + v["note"][:60] for k, v in P.items()})
