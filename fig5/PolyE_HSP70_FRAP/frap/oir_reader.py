"""Minimal reader for Olympus FV3000 .oir time-lapse files (single file, XYCT)."""
import re
import struct
import numpy as np

_UUID = rb"[0-9a-f]{8}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{4}-[0-9a-f]{12}"
_BLOCK = re.compile(rb"(t(\d{3,5})_\d+_\d+_(" + _UUID + rb")_(\d+)|REF_LSM\d+_(" + _UUID + rb")_(\d+))")
_NONPRINT = re.compile(rb"[^\x09\x0a\x0d\x20-\x7e]")


def _xml_blocks(data):
    for m in re.finditer(rb"<\?xml", data):
        s = m.start()
        e = _NONPRINT.search(data, s).start()
        yield data[s:e]


def read_oir(path):
    with open(path, "rb") as fh:
        data = fh.read()
    buf = np.frombuffer(data, dtype=np.uint8)

    # last imageProperties block holds the final acquisition metadata
    props = [x for x in _xml_blocks(data) if b"<lsmimage:imageProperties" in x[:400]][-1].decode()
    W = int(re.search(r"<commonimage:width>(\d+)<", props).group(1))
    H = int(re.search(r"<commonimage:height>(\d+)<", props).group(1))
    px = float(re.search(r"<commonphase:length>\s*<commonparam:x>([^<]+)<", props).group(1))

    # channel order + dye names (acquisition section lists "Phase 1" channels with dyeName)
    ch_ids = re.findall(r'<commonphase:channel id="(' + _UUID.decode() + r')" order="(\d+)"', props)
    ch_ids = [c for c, _ in sorted(set(ch_ids), key=lambda t: int(t[1]))]
    acq = props[props.find("<commonphase:name>Phase 1<"):]
    dye_by_ch = {}
    for i, cid in enumerate(ch_ids):
        blk = re.search(r'<commonphase:channel [^>]*id="' + cid + r'".*?</commonphase:channel>', acq, re.S)
        d = re.search(r"<lsmimage:dyeName>([^<]*)<", blk.group(0)) if blk else None
        dye_by_ch[cid] = d.group(1) if d else f"CH{i + 1}_TD"
    imaging_roi = re.search(r'name="1R".*?coordinates height="(\d+)" width="(\d+)" x="(\d+)" y="(\d+)"', props, re.S)
    roi = dict(h=int(imaging_roi.group(1)), w=int(imaging_roi.group(2)),
               x=int(imaging_roi.group(3)), y=int(imaging_roi.group(4))) if imaging_roi else dict(h=H, w=W, x=0, y=0)
    stim = re.search(r'name="1S".*?coordinates x="(\d+)" y="(\d+)"', props, re.S)
    stim_xy = (int(stim.group(1)), int(stim.group(2))) if stim else None
    events = {k: float(v) for k, v in re.findall(r"<event:name>([^<]+)</event:name>\s*<event:time>([^<]+)<", data.decode("latin1"))}

    # per-frame timestamps (ms)
    times = {}
    for x in _xml_blocks(data):
        if b"frameProperties" in x[:400]:
            m = re.search(rb'id="t(\d+)_', x)
            p = re.search(rb"<commonframe:position>([^<]+)<", x)
            times[int(m.group(1))] = float(p.group(1))
    T = max(times)
    t_ms = np.array([times[i] for i in range(1, T + 1)])

    # pixel blocks: <int32 name_len><name><int32 nbytes><int32 4><pixels uint16>
    ch_index = {c: i for i, c in enumerate(ch_ids)}
    stack = np.zeros((T, len(ch_ids), H, W), np.uint16)
    ref = {}
    filled = np.zeros((T, len(ch_ids)), bool)
    for m in _BLOCK.finditer(data):
        s, e = m.start(), m.end()
        if struct.unpack("<i", data[s - 4:s])[0] != e - s:
            continue
        nbytes, flag = struct.unpack("<ii", data[e:e + 8])
        if flag != 4 or nbytes <= 0:
            continue
        px_ = buf[e + 8:e + 8 + nbytes].view("<u2")
        if m.group(2) is not None:  # timelapse frame
            t = int(m.group(2)) - 1
            c = ch_index[m.group(3).decode()]
            if nbytes == H * W * 2 and int(m.group(4)) == 0:
                stack[t, c] = px_.reshape(H, W)
                filled[t, c] = True
        else:
            c = m.group(5).decode()
            ref.setdefault(c, []).append((int(m.group(6)), px_))
    assert filled.all(), f"missing {(~filled).sum()} planes"
    ref_imgs = {}
    for c, parts in ref.items():
        arr = np.concatenate([p for _, p in sorted(parts)])
        if arr.size % 512 == 0:
            ref_imgs[c] = arr.reshape(-1, 512)
    return dict(stack=stack, t_ms=t_ms, channels=ch_ids, dyes=dye_by_ch, pixel_um=px,
                imaging_roi=roi, stim_xy=stim_xy, events=events,
                ref={dye_by_ch.get(c, c): ref_imgs[c] for c in ref_imgs})
