"""Read camera RAW sensor samples via rawpy; detection derivative, never an edit."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np

def green_preview(mosaic,pattern,description,black,bin_factor=5):
    """Average the two green Bayer sites after channel black subtraction.

    Output pixel centers map to raw pixel blocks; no demosaic, no EXIF rotation,
    no white balance. Uneven trailing rows/columns are cropped.
    """
    a=np.asarray(mosaic)
    pat=np.asarray(pattern)
    if a.ndim!=2 or pat.shape!=(2,2) or bin_factor<1:raise ValueError('2D Bayer data and positive bin factor required')
    if isinstance(description,bytes):description=description.decode('ascii')
    green=[(i,j,int(pat[i,j])) for i in range(2) for j in range(2) if description[int(pat[i,j])]=='G']
    if len(green)!=2:raise ValueError('requires two green sites per Bayer block')
    step=2*bin_factor;h=a.shape[0]//step*step;w=a.shape[1]//step*step
    if not h or not w:raise ValueError('input too small')
    z=sum(a[i:h:2,j:w:2].astype(np.float32)-float(black[c]) for i,j,c in green)/2.
    b=z.reshape(h//step,bin_factor,w//step,bin_factor).mean(axis=(1,3),dtype=np.float64).astype(np.float32)
    # Exact average green-site coordinate; for standard Bayer, centroid is cell center.
    off=[float(np.mean([j for i,j,c in green])+bin_factor-1),float(np.mean([i for i,j,c in green])+bin_factor-1)]
    return b,dict(raw_crop_wh=[w,h],raw_xy_step=step,raw_xy_origin=off,green_sites=[list(s) for s in green])

def read_raw(path,bin_factor=5):
    import rawpy
    with rawpy.imread(str(path)) as raw:
        mosaic=raw.raw_image_visible
        pattern=raw.raw_colors_visible[:2,:2].copy()
        img,mapping=green_preview(mosaic,pattern,raw.color_desc,raw.black_level_per_channel,bin_factor)
        sz=raw.sizes
        full=[int(sz.raw_width),int(sz.raw_height)]
        margin=[int(sz.left_margin),int(sz.top_margin)]
        if raw.raw_image.shape!=(full[1],full[0]) or margin[0]+mosaic.shape[1]>full[0] or margin[1]+mosaic.shape[0]>full[1]:
            raise ValueError('inconsistent LibRaw sensor extent')
        mapping.update(raw_full_wh=full,raw_visible_origin_full_xy=margin,
            raw_xy_origin_full=[mapping['raw_xy_origin'][0]+margin[0],mapping['raw_xy_origin'][1]+margin[1]],
            axis_layout='raw_x_right_y_down',orientation_applied=False)
        info=dict(file=Path(path).name,sha256=hashlib.sha256(Path(path).read_bytes()).hexdigest(),
            raw_visible_wh=[mosaic.shape[1],mosaic.shape[0]],libraw_flip_not_applied=int(sz.flip),raw_dtype=str(mosaic.dtype),
            raw_min=int(mosaic.min()),raw_max=int(mosaic.max()),white_level=int(raw.white_level),
            black_levels=list(map(int,raw.black_level_per_channel)),color_desc=raw.color_desc.decode('ascii'),
            visible_pattern=pattern.tolist(),preview_wh=[img.shape[1],img.shape[0]],mapping=mapping,
            preview_min=float(img.min()),preview_max=float(img.max()),preview_sha256=hashlib.sha256(img.astype('<f4').tobytes()).hexdigest(),
            rawpy_version=rawpy.__version__,libraw_version=list(rawpy.libraw_version),model_verification='public sample catalog only',sky_wcs=None)
    return img,info

def main():
    p=argparse.ArgumentParser();p.add_argument('--raw',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--preview',type=Path);p.add_argument('--bin',type=int,default=5);a=p.parse_args()
    img,info=read_raw(a.raw,a.bin);a.output.write_text(json.dumps(info,indent=2,allow_nan=False)+'\n')
    if a.preview:np.save(a.preview,img,allow_pickle=False)
if __name__=='__main__':main()
