"""Pre-bleach frames and imaging settings of every movie, for the aggregate density analysis.

Reads each FV3000 movie once and keeps only what agg_density.py needs:
  FRAP_analysis/agg_density/prebleach_frames/<name>.npz   the 3 pre-bleach frames of the mScarlet and GFP
                                                          channels (uint16), the pixel size and the time
                                                          stamps of those frames
  FRAP_analysis/agg_density/imaging_settings.csv          detector, laser and scan settings of the
                                                          mScarlet and GFP channels of each movie

Run once with the raw movies present (see paths.py); agg_density.py then works from these files.
"""
import os, re
import numpy as np
import pandas as pd

from oir_reader import read_oir, _xml_blocks
from paths import ROOT, raw_movies

N_PRE = 3
OUT = os.path.join(ROOT, 'agg_density')


def settings(path, d):
    """Detector (voltage, gain, offset), laser transmissivity and scan settings for the image channels."""
    with open(path, 'rb') as fh:
        data = fh.read()
    props = [x for x in _xml_blocks(data) if b'<lsmimage:imageProperties' in x[:400]][-1].decode()
    row = {}
    for ch in d['channels']:
        dye = d['dyes'][ch]
        key = 'rfp' if dye.startswith('mSca') else 'gfp' if dye.startswith('EGFP') else None
        if key is None:
            continue
        pmts = re.findall(r'<lsmparam:pmt channelId="' + ch + r'" detectorId="([^"]+)">\s*<lsmparam:voltage>([^<]+)<'
                          r'/lsmparam:voltage>\s*<lsmparam:offset>([^<]+)</lsmparam:offset>\s*<lsmparam:gain>([^<]+)<', props)
        if len(set(pmts)) != 1:
            raise RuntimeError(f'{path}: {len(set(pmts))} different detector settings for {dye}')
        det, v, o, g = pmts[0]
        row.update({f'{key}_dye': dye, f'{key}_detector': det, f'{key}_voltage': float(v),
                    f'{key}_offset': float(o), f'{key}_gain': float(g)})
    for nm in ('488', '561'):
        t = re.search(r'<lsmparam:mainLaser laserDataId="LD' + nm + r'_\d+Imaging_main_phase_1">\s*<commonparam:power>([^<]+)<'
                      r'/commonparam:power>\s*<commonparam:transmissivity>([^<]+)<', props)
        row[f'laser{nm}_power'], row[f'laser{nm}_transmissivity'] = float(t.group(1)), float(t.group(2))
    row['zoom'] = float(re.search(r'<lsmparam:zoom>([^<]+)<', props).group(1))
    row['bit_depth'] = int(re.search(r'<commonphase:bitCounts>(\d+)<', props).group(1))
    row['scanner'] = re.search(r'<lsmimage:scannerType>([^<]+)<', props).group(1)
    integ = re.search(r'<lsmparam:integration>\s*<commonparam:type>([^<]+)</commonparam:type>\s*<commonparam:count>(\d+)<', props)
    row['integration'] = f'{integ.group(1)} x{integ.group(2)}' if integ else ''
    row['pinhole_um'] = float(re.search(r'<fvCommonphase:pinholeDiameter>([^<]+)<', props).group(1))
    row['pixel_um'] = d['pixel_um']
    row['frame_h'], row['frame_w'] = d['stack'].shape[2:]
    return row


def main():
    os.makedirs(os.path.join(OUT, 'prebleach_frames'), exist_ok=True)
    rows = []
    for f in raw_movies():
        name = os.path.basename(f)[:-8]
        d = read_oir(f)
        ci = {d['dyes'][c][:4]: i for i, c in enumerate(d['channels'])}
        pre = d['stack'][:N_PRE]
        np.savez_compressed(os.path.join(OUT, 'prebleach_frames', name + '.npz'),
                            rfp=pre[:, ci['mSca']], gfp=pre[:, ci['EGFP']], pixel_um=d['pixel_um'],
                            t_ms=d['t_ms'][:N_PRE])
        row = dict(name=name, group=name.split('_')[0], **settings(f, d))
        row['rfp_max_pre'] = int(pre[:, ci['mSca']].max())
        row['gfp_max_pre'] = int(pre[:, ci['EGFP']].max())
        rows.append(row)
        print(name, {k: row[k] for k in ('rfp_voltage', 'laser561_transmissivity', 'gfp_voltage',
                                         'laser488_transmissivity', 'rfp_max_pre')}, flush=True)
    pd.DataFrame(rows).to_csv(os.path.join(OUT, 'imaging_settings.csv'), index=False)


if __name__ == '__main__':
    main()
