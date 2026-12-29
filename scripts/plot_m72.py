"""Plot stored M2-72 numerical results. No trajectory search or hardware calls."""
from collections import Counter, defaultdict
import json
import math
from pathlib import Path
import sys

from PIL import Image, ImageDraw

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from scripts.plot_m71 import font

OUT = ROOT / "results" / "M2-72"
INK, MUTED, RULE = "#102D44", "#486378", "#CCDBE3"
PAPER, SEA, BLUE = "#FAFCFD", "#08756C", "#426D98"
TIMES = {1: "#F1F4C1", 2: "#D9EFB7", 4: "#AEE7C2", 8: "#81D7CD",
         15: "#39B5B1", 30: "#187995", 60: "#173E68"}
SKIP, FAIL = "#DBE1E8", "#B54B36"
VISIBILITY = {"partial_field", "below_or_horizon", "very_low"}
NAMES = {
    "M42_east": "M42 东侧", "M42_meridian": "M42 过中天", "M42_west": "M42 西侧",
    "M31_east": "M31 东侧", "M31_meridian": "M31 过中天", "M31_west": "M31 西侧",
    "equator_east": "天赤道东侧", "equator_west": "天赤道西侧",
    "zenith": "天顶", "nadir": "天底", "south_pole": "赤纬 −89.95°",
    "north_pole": "赤纬 +89.95°", "polar_north": "赤纬 +88.5°",
    "polar_south": "赤纬 −88.5°", "horizon": "地平线", "horizon_up": "极低空",
    "south_field": "南天区", "cross_equator": "南赤纬天区",
    "low_north": "北方低空", "southern_transit": "南天过中天", "north_field": "北天区",
    "equatorial_low": "低空偏东", "west_mid": "西侧中空", "south_high": "南天高空",
}


def load():
    def read(tag):
        lines = (OUT / (tag + ".jsonl")).read_text(encoding="utf-8").splitlines()
        data = [json.loads(line) for line in lines]
        table = {(r["i"], r["j"]): r for r in data}
        if len(table) != len(data):
            raise ValueError(f"Duplicate records in {tag}")
        return table
    sky = read("sky")
    if set(sky) != {(i, j) for i in range(66) for j in range(24)}:
        raise ValueError("Need the complete sky.jsonl matrix.")
    good = [r for r in sky.values() if r["status"] == "pass"]
    expect = set()
    # Independently verify that all selected extremes were audited. Never
    # render a partially written audit file as a completed comparison.
    for group, metric in (("mm", "model_px"), ("j", "full_px"), ("lens", "center_px")):
        for value in {r[group] for r in good}:
            row = max((r for r in good if r[group] == value), key=lambda r: r[metric])
            expect.add((row["i"], row["j"]))
    for metric in ("full_px", "center_px", "radial_um", "phase_px"):
        row = max(good, key=lambda r: r[metric])
        expect.add((row["i"], row["j"]))
    audit = read("audit")
    if set(audit) != expect:
        raise ValueError(f"Need the complete audit.jsonl selection ({len(expect)} records).")
    for pair, row in audit.items():
        if any(row[key] != sky[pair][key] for key in ("lens", "target", "mm")):
            raise ValueError("Mismatched audit")
    return list(sky.values()), list(audit.values())


def plot():
    rows, audit = load()
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["j"], row["mm"]].append(row)
    focals = sorted({r["mm"] for r in rows})
    if len(focals) != 32:
        raise ValueError("Unexpected focal grouping")
    names = {r["j"]: r["target"] for r in rows}
    counts = Counter(r["status"] for r in rows)
    skipped = sum(counts[k] for k in VISIBILITY)
    failed = len(rows) - counts["pass"] - skipped
    image = Image.new("RGB", (1830, 1640), PAPER)
    draw = ImageDraw.Draw(image)

    def label(x, y, s, size=24, ink=INK, bold=False, anchor="lm"):
        draw.text((x, y), str(s), font=font(size, bold), fill=ink, anchor=anchor)

    def rule(y):
        draw.line((54, y, 1776, y), fill=RULE, width=2)

    label(52, 59, "不同天区与焦距下的追踪曝光", 47, INK, True)
    label(1775, 62, "M2-72    /    离线合成试验", 26, MUTED, anchor="rm")
    label(55, 122, f'66 个镜头焦距组合 × 24 种姿态，共 {len(rows):,} 组', 27)
    label(1775, 122, f'初筛通过 {counts["pass"]:,} 组     可见性排除 {skipped} 组     其余未通过 {failed} 组',
          27, MUTED, anchor="rm")
    rule(163)
    label(54, 209, "曝光档位（秒）", 25, INK, True)
    keys = [(str(t), c) for t, c in TIMES.items() if any(r.get("seconds") == t for r in rows)]
    for k, (value, color) in enumerate(keys):
        x = 256 + k*97
        draw.rectangle((x, 196, x+40, 222), fill=color)
        label(x+51, 208, value)
    poles = failed and all(r.get("reason") == "pole_parameter_singularity" for r in rows
                           if r["status"] not in VISIBILITY | {"pass"})
    blocked = "近极点拟合拒绝" if poles else "未通过"
    for x, color, title in ((929, SKIP, "可见性排除"), (1144, FAIL, blocked), (1390, INK, "同焦距仅部分组合通过")):
        draw.rectangle((x, 196, x+37, 222), fill=color)
        if color == INK:
            draw.rectangle((x, 196, x+37, 222), fill=SKIP)
            draw.polygon([(x,196), (x+16,196), (x,212)], fill=INK)
        label(x+51, 208, title, 23)
    label(54, 263, "横轴为焦距（mm）。同焦距的镜头全部通过时取最短通过档，部分通过时标出未通过类别并加黑角。", 24, MUTED)

    left, top, w, h = 370, 340, 44, 33
    label(54, top-32, "姿态", 22, MUTED, True)
    label(258, top-32, "高度角", 22, MUTED, True, "rm")
    label(346, top-32, "通过数", 22, MUTED, True, "rm")
    for i, mm in enumerate(focals):
        label(left+i*w+w//2-1, top-31, mm, 21, MUTED, True, "mm")
    for j in range(24):
        y = top + j*h
        alt = grouped[j, focals[0]][0]["alt"]
        if abs(alt) < .01:
            alt = 0.
        passed = sum(r["status"] == "pass" for mm in focals for r in grouped[j, mm])
        label(54, y+15, NAMES[names[j]], 20)
        label(258, y+15, f"{alt:.1f}°", 20, MUTED, anchor="rm")
        label(346, y+15, f"{passed}/66", 20, INK if passed else MUTED, anchor="rm")
        for i, mm in enumerate(focals):
            group = grouped[j, mm]
            accepted = [r["seconds"] for r in group if r["status"] == "pass"]
            if len(accepted) == len(group):
                color = TIMES[min(accepted)]
            elif any(r["status"] not in VISIBILITY | {"pass"} for r in group):
                color = FAIL
            else:
                color = SKIP
            x = left+i*w
            draw.rectangle((x, y, x+w-3, y+h-3), fill=color)
            if 0 < len(accepted) < len(group):
                draw.polygon([(x, y), (x+14, y), (x, y+14)], fill=INK)
    label(54, 1172, "初筛预拍跨度 90 秒。灰色包含低仰角、地平线及以下、视场可能越过地平线。曝光档位只在 1 至 60 秒的离散候选中选取。", 23, MUTED)
    rule(1210)

    valid = [r for r in audit if r.get("burst") in ("pass", "failed")]
    if not valid:
        raise ValueError("No paired before/after measurements")
    passed = sum(r["burst"] == "pass" for r in valid)
    label(54, 1267, "稠密复验中的最坏拖线", 35, INK, True)
    label(1775, 1267, f"选取 {len(audit)} 组极值样本    ·    可配对 {len(valid)} 组    ·    分段通过 {passed} 组",
          26, MUTED, anchor="rm")
    data = [[max(r[f"{region}_{phase}_px"] for r in valid) for phase in ("before", "after")]
            for region in ("center", "edge")]
    scale = 1080 / max(max(pair) for pair in data)
    if not math.isfinite(scale) or scale <= 0:
        raise ValueError("Invalid trail scale")
    for k, (region, pair) in enumerate(zip(("中央", "外围"), data)):
        y = 1353 + 110*k
        label(54, y+21, region, 30, INK, True)
        for n, (measure, color, title) in enumerate(zip(pair, (BLUE, SEA), ("单张追踪", "分段配准"))):
            by = y + 43*n
            label(211, by, title, 24, MUTED)
            stop = 380+round(measure*scale)
            draw.rectangle((380, by-12, stop, by+12), fill=color)
            label(stop+18, by, f"{measure:.3f} px", 25, INK, True)
    label(54, 1589, "相同净曝光，按各栏单独取最大值。外围采样至画幅宽高的 99%，图示几何拖线未加漂移预算，未计多次读出噪声。", 23, MUTED)
    image.save(OUT / "sky-coverage.png")


if __name__ == "__main__":
    plot()
