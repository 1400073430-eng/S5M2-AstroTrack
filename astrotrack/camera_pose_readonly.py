"""Allowlisted camera metadata and documented live-level candidate validation.

No camera connection, firmware changes, undocumented commands, SDK redistribution.
"""
import argparse,hashlib,json,math,subprocess
from pathlib import Path

FIELDS=('FirmwareVersion','RollAngle','PitchAngle','AccelerometerX','AccelerometerY','AccelerometerZ','CameraOrientation','ShutterType')

def _num(v):
    return isinstance(v,(float,int)) and not isinstance(v,bool) and math.isfinite(v)

def metadata_candidate(doc,extension):
    raw=extension.lower()=='.rw2'
    group='Doc1' if raw else 'Main'
    model=doc.get('IFD0:Main:Model')
    if model!='DC-S5M2':
        return dict(status='unsupported_model',model=model,orientation_uncertainty_deg=None)
    if raw and doc.get('IFD0:Doc1:Model')!=model:
        return dict(status='inconsistent_embedded_model',model=model,orientation_uncertainty_deg=None)
    vals={k:doc.get('Panasonic:'+group+':'+k) for k in FIELDS}
    if not all(_num(vals[k]) and abs(vals[k])<=180 for k in ('RollAngle','PitchAngle')):
        return dict(status='unavailable',reason='pose_tags_missing_or_invalid',model=model,orientation_uncertainty_deg=None)
    acc=[vals[k] for k in ('AccelerometerX','AccelerometerY','AccelerometerZ')]
    acc=acc if all(_num(n) for n in acc) else None
    return dict(status='metadata_candidate',model=model,metadata_group='embedded_jpeg_makernote' if raw else 'jpeg_makernote',
        roll_deg_clockwise=vals['RollAngle'],pitch_deg_upward=vals['PitchAngle'],accelerometer_xyz_counts=acc,
        firmware_tag=vals['FirmwareVersion'],camera_orientation_code=vals['CameraOrientation'],
        shutter_type_code=vals['ShutterType'],orientation_uncertainty_deg=None,exposure_sample_time_ns=None,
        absolute_heading_deg=None,actual_camera_verified=False)

def extract(exiftool,path):
    path=Path(path)
    if path.suffix.lower() not in ('.rw2','.jpg','.jpeg'):raise ValueError('RW2 or JPEG required')
    # Explicit allowlist: no GPS, serial, private strings, or unrelated tags.
    cmd=[str(exiftool),'-j','-G1:3','-a','-n','-Model',*['-'+k for k in FIELDS],str(path.resolve())]
    p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=15,check=True)
    rows=json.loads(p.stdout)
    if len(rows)!=1:raise ValueError('expected one metadata record')
    candidate=metadata_candidate(rows[0],path.suffix)
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    candidate.update(filename=path.name,sha256=h.hexdigest())
    return candidate

def live_level_candidate(record):
    """Validate an already supplied documented SDK level result, not camera I/O.

    Host receive brackets do not certify on-camera sample time.
    """
    if record.get('sdk_return_ok') is not True:return dict(status='unavailable',reason='sdk_return_failure')
    size=record.get('level_size_bytes')
    if size==0:return dict(status='unavailable',reason='level_data_absent')
    if type(size)!=int or size!=4:return dict(status='invalid',reason='unexpected_documented_level_size')
    roll,pitch=record.get('roll_tenth_deg'),record.get('pitch_tenth_deg')
    if any(type(x)!=int or not -900<=x<=900 for x in (roll,pitch)):
        return dict(status='invalid',reason='invalid_level_range')
    # Keep native signs explicit; never assume optical axes or expose a yaw.
    return dict(status='live_level_candidate',roll_deg_clockwise_from_lcd=roll/10,pitch_deg_lens_down=pitch/10,
                native_resolution_deg=.1,orientation_uncertainty_deg=None,exposure_sample_time_ns=None,
                absolute_heading_deg=None,actual_camera_verified=False)

def main():
    p=argparse.ArgumentParser();p.add_argument('--exiftool',type=Path,required=True);p.add_argument('--input',type=Path,nargs='+',required=True);p.add_argument('--output',type=Path)
    a=p.parse_args();r=dict(rows=[extract(a.exiftool,f) for f in a.input])
    txt=json.dumps(r,indent=2,allow_nan=False)+'\n'
    if a.output:a.output.write_text(txt)
    else:print(txt,end='')
if __name__=='__main__':main()
