"""Draw the M2-71 comparison from the saved summaries only. Requires Pillow."""
import csv
from functools import lru_cache
import json
from pathlib import Path

from PIL import Image, ImageDraw, ImageFont


OUT = Path(__file__).resolve().parents[1] / "results" / "M2-71"
NAVY, MUTED, RULE = "#132F47", "#405D70", "#CCDAE0"
TEAL, RED, BLUE = "#007465", "#A7412C", "#3E749A"


@lru_cache(None)
def font(size, bold):
    weight = "Bold" if bold else "Regular"
    for path, index in (
        (f"C:/Windows/Fonts/{'msyhbd' if bold else 'msyh'}.ttc", 0),
        (f"/usr/share/fonts/opentype/noto/NotoSansCJK-{weight}.ttc", 2),
        ("/System/Library/Fonts/PingFang.ttc", 0),
        ("/usr/share/fonts/truetype/wqy/wqy-zenhei.ttc", 0),
        ("NotoSansCJKsc-" + weight + ".otf", 0),
    ):
        try:
            return ImageFont.truetype(path, size, index=index)
        except OSError:
            continue
    raise RuntimeError("Install Noto Sans CJK (fonts-noto-cjk) to render Chinese labels.")


def load():
    def read(path):
        return json.loads((OUT / path).read_text(encoding="utf-8-sig"))
    with (OUT / "orion/comparison.csv").open(encoding="utf-8-sig", newline="") as f:
        rows = {r["name"]: r for r in csv.DictReader(f)}
    preview = read("preview/summary.json")
    extra = read("preview/early.json")
    if not (preview["synthetic"] and not preview["hardware_approved"]
            and preview["fixed_duration_from_baseline"]):
        raise ValueError("Expected the fixed-duration simulation.")
    for row in rows.values():
        if (float(row["guarded_model_px"]) > .5 or float(row["next_model_px"]) <= .5
                or abs(float(row["preshot_s"]) + float(row["exposure_s"])
                       - float(row["total_s"])) > 1e-6):
            raise ValueError("Check the Orion candidate boundaries.")
    return rows, preview, extra


def plot():
    orion, preview, extra = load()
    image = Image.new("RGB", (1500, 1330), "#FAFCFD")
    draw = ImageDraw.Draw(image)

    def label(x, y, text, size=26, color=NAVY, bold=False, anchor="lm"):
        draw.text((x, y), text, fill=color, font=font(size, bold), anchor=anchor)

    def right(x, y, text, *args):
        label(x, y, text, *args, anchor="rm")

    def rule(y):
        draw.line((54, y, 1446, y), fill=RULE, width=2)

    label(54, 60, "减少预拍张数，能省多少时间？", 47, NAVY, True)
    right(1446, 61, "M2-71    /    离线合成试验", 25, MUTED)
    rule(111)
    label(54, 158, "01    70 mm 拍摄 M42", 33, NAVY, True)
    label(457, 160, "按各方案重新搜索正式曝光，四组均须通过中心 0.50 px 门槛", 25, MUTED)
    label(58, 226, "预拍张数", 23, MUTED)
    for x, c, t in [(312, BLUE, "预拍（含等待）"), (558, TEAL, "单张正式曝光")]:
        draw.rectangle((x, 217, x + 23, 235), fill=c)
        label(x + 35, 226, t, 23, MUTED)
    for x, t in [(1025, "预拍"), (1158, "曝光"), (1296, "合计"), (1441, "曝光变化")]:
        right(x, 226, t, 23, MUTED)
    rule(251)
    keys = ("original", "triples", "short_triples", "five", "short", "fast", "minimal")
    scale = 589 / max(float(orion[k]["total_s"]) for k in keys)
    for i, key in enumerate(keys):
        r = orion[key]
        native = r["native"] == "True"
        if native != (i < 3):
            raise ValueError("Check the grouping of the Orion trials.")
        y = 286 + 54*i + (22 if not native else 0)
        if key == "short_triples":
            draw.rounded_rectangle((45, y-25, 1454, y+25), radius=9, fill="#DCF2EB")
        if i == 3:
            rule(y-38)
        kind = {"original": "基准", "triples": "原组取 3 张", "short_triples": "重新分组"}.get(key, "单张组试验")
        label(58, y, f'{r["photos"]} 张', 26, NAVY, native)
        label(155, y, kind, 23, MUTED)
        end = 312 + round(float(r["total_s"])*scale)
        mid = 312 + round(float(r["preshot_s"])*scale)
        draw.rectangle((312, y-11, mid-1, y+11), fill=BLUE)
        draw.rectangle((mid, y-11, end, y+11), fill=TEAL)
        right(1025, y, r["preshot_s"] + " s")
        right(1158, y, r["exposure_s"] + " s", 26, TEAL, True)
        right(1296, y, r["total_s"] + " s")
        right(1441, y, "—" if i == 0 else "−" + r["loss_s"] + " s", 25, MUTED)

    r = orion["short_triples"]
    label(55, 698, f'15 张重分组能省 {r["saved_s"]} 秒预拍，正式曝光少 {r["loss_s"]} 秒。', 26, TEAL, True)
    right(1446, 698, "合计不含切换、读出和处理时间", 23, MUTED)
    rule(740)

    spans = ("90", "180")
    n = sum(preview[s]["baseline"]["count"] for s in spans)
    label(54, 792, f"02    固定原曝光的 {n} 组对照", 33, NAVY, True)
    right(1446, 795, "蓝点为保留的星场采样时刻，横向距离按时间比例绘制", 24, MUTED)
    label(58, 858, "选取方式", 23, MUTED)
    label(335, 858, "5 个采样时刻", 23, MUTED)
    for x, s in [(842, "原跨度 90 秒"), (1047, "原跨度 180 秒"),
                 (1252, "通过 / 总数"), (1441, "未通过率")]:
        right(x, 858, s, 23, MUTED)
    rule(885)
    variants = [("baseline", "完整 5 帧", (0, 1, 2, 3, 4)),
                ("spaced3", "分散取 3 帧", (0, 3, 4)),
                ("first3", "仅用前 3 帧", (0, 1, 2)),
                ("first4", "仅用前 4 帧", (0, 1, 2, 3))]
    for i, (key, title, used) in enumerate(variants):
        y = 922 + 54*i
        label(58, y, title, 26, NAVY, True)
        draw.line((341, y, 602, y), fill=RULE, width=3)
        for j, t in enumerate((0, 2, 4, 6, 9)):
            x = 341 + t*29
            draw.ellipse((x-10, y-10, x+10, y+10), fill=BLUE if j in used else "#FAFCFD",
                         outline=BLUE if j in used else "#A2B6C4", width=3)
        passed = rejected = 0
        for x, span in zip((842, 1047), spans):
            rec = preview[span][key]
            passed += rec["pass_count"]
            rejected += rec["reject_or_fail"]
            right(x, y, f'{rec["span_avg"]:g} s')
        if passed + rejected != n:
            raise ValueError("Different sample counts across preview policies.")
        right(1252, y, f"{passed} / {n}", 26, NAVY, True)
        right(1441, y, f"{rejected / n:.2%}", 26, TEAL if passed > rejected else RED, True)
    label(55, 1134, "分散取样保留了首尾时刻，可减帧但不缩短跨度。这里每帧代表一个星场样本，与上方原始照片分组不同。", 23, MUTED)
    rule(1174)
    total = sum(extra[s]["total"] for s in spans)
    early = sum(extra[s]["total"] - extra[s]["stop_counts"].get("5", 0) for s in spans)
    passed = sum(extra[s]["status"]["pass"] for s in spans)
    label(54, 1221, f"03    另测 {total} 例", 30, NAVY, True)
    label(346, 1223, f"目标曝光约为原值的 98%，{early} 例在第 3 或第 4 帧提前结束，最终 {passed} 例通过。", 25)
    times = "    /    ".join(f'{s} 秒组平均采样跨度 {extra[s]["mean_time_s"]:.1f} 秒' for s in spans)
    label(346, 1274, times, 24, MUTED)
    image.save(OUT / "preview-comparison.png")


if __name__ == "__main__":
    plot()
