"""Numerical PSF heatmaps from noiseless simulations, not a photograph."""
import os
import sys
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from scripts.m70_pixels import (OUT, load, scenario, schedule, partition, tracks, reference, GEOMETRIES,
    star, json, np, CROP, GRID, shape_stats, lucy_patch, stack_region)
from PIL import Image, ImageDraw, ImageFont


def series(row, sim):
    lens,z,truth,m=scenario(row)
    n,_=schedule(lens,z,m)
    mid,_=partition(m,n)
    t=(np.arange(64*n)+.5)*row["seconds"]/(64*n)
    g=GEOMETRIES[0]
    r=next(x for x in sim if x["lens"]==row["lens"] and x["mm"]==row["mm"] and
           x["target"]==row["target"] and x["region"]=="edge" and x["span_um"]==g)
    loc=np.array(r["location"])
    guess=tracks(loc[None,:],t,lens,z,m)[:,0]-loc
    measured=tracks(loc[None,:]+[.23,-.31],t,lens,truth,m,span=g,projector=reference)[:,0]-loc
    parts=[star(offsets) for offsets in np.split(measured,n)]
    a=np.mean(parts,axis=0)
    b=lucy_patch(a,guess-guess.mean(axis=0),0.)
    c=stack_region(parts,[loc-32]*n,mid,GRID+loc,lens,z,m)
    for j,(name,values) in enumerate(zip(("single","lucy5","segmented"),(a[CROP],b[CROP],c))):
        ratio=shape_stats(values)["axis_ratio"]
        if abs(ratio-r["noiseless"][name]["axis_ratio"])>1e-8:
            raise ValueError("wrong field")
        yield values,ratio,("%d × %.2g s"%(n,row["seconds"]/n) if j==2 else "")


def plot():
    records=json.loads((OUT/"pixels.json").read_text())["data"]
    img=Image.new("RGB",(1250,828),"#f5f8fa")
    draw=ImageDraw.Draw(img)
    def label(x,y,s,size=25,ink="#102e45",bold=False,anchor="mm"):
        fonts=[Path(os.environ.get("ASTROTRACK_CJK_FONT",".")),
               Path(os.environ.get("WINDIR","."))/"Fonts"/("msyhbd.ttc" if bold else "msyh.ttc"),
               Path("/usr/share/fonts/opentype/noto/NotoSansCJK-Regular.ttc")]
        path=next((p for p in fonts if p.is_file()),None)
        if path is None:
            raise FileNotFoundError("Set ASTROTRACK_CJK_FONT to a Chinese font file")
        font=ImageFont.truetype(str(path),size)
        draw.text((x,y),s,font=font,fill=ink,anchor=anchor)
    label(43,50,"边缘星点形状  /  相同净曝光时间",38,bold=True,anchor="lm")
    label(1208,52,"M2-70    无噪声仿真",22,"#48647a",anchor="rm")
    draw.line((43,98,1207,98),fill="#b1c5d4",width=2)
    centers=(401,704,1007)
    for x,s in zip(centers,("单张追踪","单张局部复原","分段配准叠加")):
        label(x,140,s,26,bold=True)
    rows=load()
    for i,(mm,obj,lens) in enumerate(((70,"M31","70-300"),(150,"M42","28-200"))):
        row=next(r for r in rows if lens in r["lens"] and r["mm"]==mm and
                 r["target"]==obj and r["preview_s"]==180)
        y=286+i*293
        label(46,y-50,f"{mm} mm",33,bold=True,anchor="lm")
        label(46,y-3,f"{obj}  ·  {row['seconds']:g} s",24,anchor="lm")
        label(46,y+42,f"{lens} mm",21,"#49667c",anchor="lm")
        for j,(x,(a,ratio,_)) in enumerate(zip(centers,series(row,records))):
            q=a[10:31,10:31]
            for v,u in np.ndindex(q.shape):
                # Per-cell intensity is from the same absolute scale for all cases.
                f=np.sqrt(np.clip(q[v,u]/.14,0,1))
                rgb=tuple(int(z) for z in (12+243*f,27+228*f,48+207*f))
                x0=x-105+u*10
                y0=y-105+v*10
                draw.rectangle([x0,y0,x0+9,y0+9],fill=rgb)
            label(x,y+131,f"轴比  {ratio:.3f}",24,ink="#04695f" if j==2 else "#17394e",bold=True)
        n=next(r["n"] for r in records if r["mm"]==mm and r["target"]==obj)
        label(1168,y-18,f"{n} 帧",20,"#04695f")
        label(1168,y+16,f"× {row['seconds']/n:g} s",19,"#04695f")
    draw.line((43,753,1207,753),fill="#b1c5d4",width=2)
    label(43,790,"每格 21 × 21 像素  ·  统一平方根色阶  ·  长短轴比越接近 1 越圆  ·  未计多次读出噪声",22,"#436075",anchor="lm")
    img.save(OUT/"edge-stars.png")


if __name__=="__main__":
    plot()
