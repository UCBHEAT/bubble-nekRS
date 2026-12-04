"""Postprocess and animate one run of this study with ParaView.

  pvbatch animate.py post <run dir> <first> <last>
      Bubble statistics for checkpoints first..last-1 (0-based) ->
      <run dir>/post/post_<first>.csv
  python3 animate.py merge <run dir>
      Join the chunks, unwrap the periodic centroid track -> <run dir>/post.csv
  pvbatch animate.py frames <run dir> <first> <last> <label>
      Render checkpoints first..last-1 -> <run dir>/frames/frame_<i>.png

The look is a zoomed-in 3D bubble view (no main outline box, deterministic
Every-Nth-Point velocity arrows on the z = 0 slice, Cull Frontface on the
psi = 0.5 bubble surface, log c in [1e-2, 1.0] with sparse labels, and a
zoomed-out domain inset in the bottom-right corner of the 3D panel) alongside
the bubble rise velocity, MTC and Sh charts with a current time marker. Adapted from gpu/mesh-sensitivity/animate.py for
cluster-agnostic rendering via frame_one.py, render-ckpts.sh, or local-render.sh
(OSMesa or EGL pvbatch).
"""
import builtins
import csv
import glob
import math
import os
import re
import sys

import numpy as np

T_END = 30.0   # chart time axes end here (or at the last checkpoint, if later): the same for every case

POST_COLUMNS = [
    "Time", "gas_volume", "d_eq", "x_c", "y_c", "z_c",
    "u_b", "v_b", "w_b", "u_l", "v_l", "w_l", "rise_velocity", "slip_speed",
    "contour_area", "width_x", "width_z", "height_y", "aspect_ratio",
    "max_speed_gas", "max_speed_liquid", "c_gas_mean",
]


def checkpoints(run):
    """Every checkpoint of a run as (part .nek5000 file, time), in time order.

    Each job's checkpoints (part<N>/, see prepare-restart.sh) are written in
    that job's element order with the coordinates in its first file, so every
    part is read as its own series rather than through the run's links.
    """
    parts = glob.glob(os.path.join(run, "part[0-9]*"))
    parts = sorted(parts, key=lambda d: int(os.path.basename(d)[4:])) or [run]
    out = []
    for part in parts:
        files = _ckpts(run, part)
        if not files:
            continue
        nek = os.path.join(part, "animate.nek5000")
        tmp = "{}.{}".format(nek, os.getpid())
        with open(tmp, "w") as f:
            pars = glob.glob(os.path.join(run, "*.par")) or [""]
            case = os.path.basename(pars[0])[:-4] if pars else "bubble"
            f.write(" filetemplate: {}%01d.f%05d\n firsttimestep: 0\n"
                    " numtimesteps: {}\n".format(case, len(files)))
        os.rename(tmp, nek)
        for fn in files:
            with open(fn, "rb") as fh:
                out.append((nek, float(fh.read(132).split()[7])))
    return sorted(out, key=lambda c: c[1])


def _ckpts(run, part):
    """Checkpoint files of one part, with the case name taken from the run's .par.

    The original hardcoded `bubble3d0` (the gpu/pid-centering case). Runs here write `bubble0.f*`,
    so derive the prefix instead of assuming it.
    """
    pars = glob.glob(os.path.join(run, "*.par")) or [""]
    case = os.path.basename(pars[0])[:-4] if pars else "bubble"
    pat = os.path.join(part, case + "0.f[0-9][0-9][0-9][0-9][0-9]")
    return sorted(glob.glob(pat))

def coords_file(run):
    """The first checkpoint of the run (part1/, part2/, ..., then the root) that
    carries mesh coordinates and is long enough to hold them. Each series' first
    file does, but the frame watcher prunes the rest and an earlier part may hold
    none at all: assuming part1/ made 9134627's end-of-job merge fail for both cases."""
    parts = sorted(glob.glob(os.path.join(run, "part[0-9]*")), key=lambda d: int(os.path.basename(d)[4:]))
    for part in parts + [run]:
        for fn in _ckpts(run, part):
            try:
                with open(fn, "rb") as f:
                    hdr = f.read(132).split()
                nxyz, nel, wdsz = int(hdr[2])*int(hdr[3])*int(hdr[4]), int(hdr[5]), int(hdr[1])
                if hdr[11].startswith(b"X") and os.path.getsize(fn) >= 136 + 4*nel + 3*nel*nxyz*wdsz:
                    return fn
            except (OSError, ValueError, IndexError):
                continue
    raise RuntimeError("{}: no checkpoint with mesh coordinates".format(run))


def start_time(run):
    """Where the chart time axes start: the run's first data.csv row, rounded down
    (0 for a run from rest, 20 for a fine mesh interpolated from its Nk60 parent)."""
    try:
        with open(os.path.join(run, "data.csv")) as f:
            first = next(csv.DictReader(f), None)
        return float(math.floor(float(first["Time"]))) if first else 0.0
    except (OSError, KeyError, TypeError, ValueError):
        return 0.0


def domain(run):
    """Lower corner and size of the fully periodic box domain, from the
    coordinates in any of the run's checkpoints that carry them (every series
    covers the same box; 4x8x4 in this study, 2x4x2 in gpu/match-nek5000-202605)."""
    fn = coords_file(run)
    with open(fn, "rb") as f:
        hdr = f.read(132).split()
    nxyz, nel = int(hdr[2])*int(hdr[3])*int(hdr[4]), int(hdr[5])
    dtype = np.float32 if hdr[1] == b"4" else np.float64
    # Each element's x, y and z blocks follow the endian marker and element ids.
    x = np.memmap(fn, dtype=dtype, mode="r", offset=136 + 4*nel, shape=(nel, 3, nxyz))
    lo = np.array([x[:, k].min() for k in range(3)], dtype=np.float64)
    hi = np.array([x[:, k].max() for k in range(3)], dtype=np.float64)
    return lo, hi - lo


def chart_max(path, column, default, tmin=1.0):
    """Chart axis maximum: the default, shared by this study's runs, unless the
    data after the initial transient peak at more than 2.5 times it or less
    than a tenth of it (other cases); then a round number just above them."""
    try:
        with open(path) as f:
            values = [float(r[column]) for r in csv.DictReader(f) if float(r["Time"]) > tmin]
    except (OSError, KeyError, ValueError):
        return default
    top = builtins.max(values) if values else default
    if top <= 0:   # e.g. a single statistics row with a negative rise velocity
        return default
    if 0.1*default <= top <= 2.5*default:
        return default
    step = 10.0**math.floor(math.log10(top))
    return math.ceil(1.1*top/step)*step


def open_reader(nek):
    from paraview.simple import Nek5000Reader
    r = Nek5000Reader(FileName=nek)
    r.PointArrays = ["Velocity", "S02", "S03"]  # S01 = tls, S02 = cls (psi), S03 = c
    r.UpdatePipelineInformation()
    return r


def single_block(obj):
    """The reader and contour may hand back a multiblock with one leaf."""
    from vtkmodules.vtkCommonDataModel import vtkCompositeDataSet
    if isinstance(obj, vtkCompositeDataSet):
        it = obj.NewIterator()
        it.InitTraversal()
        leaves = []
        while not it.IsDoneWithTraversal():
            leaves.append(it.GetCurrentDataObject())
            it.GoToNextItem()
        assert len(leaves) == 1, "expected a single block"
        return leaves[0]
    return obj


def point_weights(grid):
    """Quadrature weight of each point: 1/8 of every adjacent hex volume.

    The box mesh hexes are axis aligned, so each volume is the product of its
    corners' extents.
    """
    from vtkmodules.util.numpy_support import vtk_to_numpy
    xyz = vtk_to_numpy(grid.GetPoints().GetData())
    conn = vtk_to_numpy(grid.GetCells().GetConnectivityArray()).reshape(-1, 8)
    vol = np.ones(len(conn))
    for k in range(3):
        corner = xyz[:, k][conn]
        vol *= corner.max(axis=1) - corner.min(axis=1)
    return np.bincount(conn.ravel(), weights=np.repeat(vol/8.0, 8), minlength=len(xyz))


def circular_mean(weights, cos_theta, sin_theta, lo, length):
    theta = math.atan2(weights @ sin_theta, weights @ cos_theta) % (2*math.pi)
    return lo + length*theta/(2*math.pi)


def post(run, first, last):
    from paraview.simple import Contour, Delete
    from vtkmodules.util.numpy_support import vtk_to_numpy
    os.makedirs(os.path.join(run, "post"), exist_ok=True)
    out = os.path.join(run, "post", "post_{:05d}.csv".format(first))
    if os.path.exists(out):
        print("{} exists, skipping".format(out))
        return
    cps = checkpoints(run)
    LO, L = domain(run)
    r = contour = current = None
    rows = []
    for i in range(first, builtins.min(last, len(cps))):
        nek, t = cps[i]
        if nek != current:
            # A fresh reader per part: the Nek5000 reader keeps serving the old
            # part's data after a FileName change.
            if r is not None:
                Delete(contour)
                Delete(r)
            r = open_reader(nek)
            contour = Contour(Input=r, ContourBy=["POINTS", "S02"], Isosurfaces=[0.5],
                              ComputeNormals=0, ComputeScalars=0)
            current = nek
            W = None  # each part has its own element (and point) order
        r.UpdatePipeline(t)
        grid = single_block(r.GetClientSideObject().GetOutputDataObject(0))
        if W is None:
            # The mesh is static: weights and trig tables are reused every step.
            W = point_weights(grid)
            xyz = vtk_to_numpy(grid.GetPoints().GetData()).astype(np.float64)
            theta = 2*np.pi*(xyz - LO)/L
            cos_t, sin_t = np.cos(theta), np.sin(theta)
            del theta
        pd = grid.GetPointData()
        U = vtk_to_numpy(pd.GetArray("Velocity")).astype(np.float64)
        psi = np.clip(vtk_to_numpy(pd.GetArray("S02")).astype(np.float64), 0.0, 1.0)
        c = vtk_to_numpy(pd.GetArray("S03")).astype(np.float64)
        wg = W*(1.0 - psi)
        wl = W*psi
        vg, vl = wg.sum(), wl.sum()
        center = np.array([circular_mean(wg, cos_t[:, k], sin_t[:, k], LO[k], L[k]) for k in range(3)])
        ub = wg @ U/vg
        ul = wl @ U/vl
        speed = np.sqrt((U*U).sum(axis=1))

        contour.UpdatePipeline(t)
        surf = single_block(contour.GetClientSideObject().GetOutputDataObject(0))
        if surf.GetNumberOfPoints() > 0:
            p = vtk_to_numpy(surf.GetPoints().GetData()).astype(np.float64)
            tri = vtk_to_numpy(surf.GetPolys().GetConnectivityArray()).reshape(-1, 3)
            area = 0.5*np.linalg.norm(np.cross(p[tri[:, 1]] - p[tri[:, 0]],
                                               p[tri[:, 2]] - p[tri[:, 0]]), axis=1).sum()
            # Extents relative to the centroid, across periodic boundaries.
            rel = (p - center + L/2) % L - L/2
            ext = rel.max(axis=0) - rel.min(axis=0)
        else:
            area, ext = 0.0, np.zeros(3)
        rows.append({
            "Time": t, "gas_volume": vg, "d_eq": (6.0*vg/math.pi)**(1.0/3.0),
            "x_c": center[0], "y_c": center[1], "z_c": center[2],
            "u_b": ub[0], "v_b": ub[1], "w_b": ub[2],
            "u_l": ul[0], "v_l": ul[1], "w_l": ul[2],
            "rise_velocity": ub[1] - ul[1], "slip_speed": np.linalg.norm(ub - ul),
            "contour_area": area, "width_x": ext[0], "width_z": ext[2], "height_y": ext[1],
            "aspect_ratio": 0.5*(ext[0] + ext[2])/ext[1] if ext[1] > 0 else float("nan"),
            "max_speed_gas": speed[psi < 0.5].max(), "max_speed_liquid": speed[psi > 0.95].max(),
            "c_gas_mean": (wg @ c)/vg,
        })
        print("post {} t={:.4f} V_g={:.4f} y_c={:.3f} rise={:.3f} area={:.3f}".format(
            os.path.basename(run), t, vg, center[1], ub[1] - ul[1], area), flush=True)
    with open(out + ".tmp", "w") as f:
        w = csv.DictWriter(f, fieldnames=POST_COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    os.rename(out + ".tmp", out)


def merge(run):
    rows = []
    for fn in sorted(glob.glob(os.path.join(run, "post", "post_*.csv"))):
        with open(fn) as f:
            rows += [{k: float(v) for k, v in row.items()} for row in csv.DictReader(f)]
    rows.sort(key=lambda row: row["Time"])
    # Unwrap the centroid track so the bubble's distance travelled is continuous.
    LO, L = domain(run)
    prev = None
    for row in rows:
        now = np.array([row["x_c"], row["y_c"], row["z_c"]])
        if prev is None:
            unwrapped = now.copy()
        else:
            unwrapped = unwrapped + (now - prev + L/2) % L - L/2
        prev = now
        row["x_c_unwrapped"], row["y_c_unwrapped"], row["z_c_unwrapped"] = unwrapped
    columns = POST_COLUMNS + ["x_c_unwrapped", "y_c_unwrapped", "z_c_unwrapped"]
    with open(os.path.join(run, "post.csv"), "w") as f:
        w = csv.DictWriter(f, fieldnames=columns, lineterminator="\n")
        w.writeheader()
        for row in rows:
            w.writerow({k: "{:.6g}".format(row[k]) for k in columns})
    print("{}: merged {} rows into post.csv".format(run, len(rows)))


def _composite_inset(main_png, inset_png, x0=572, y0=704, border=2):
    from vtkmodules.vtkIOImage import vtkPNGReader, vtkPNGWriter
    from vtkmodules.util.numpy_support import vtk_to_numpy, numpy_to_vtk

    def read_arr(path):
        rd = vtkPNGReader()
        rd.SetFileName(path)
        rd.Update()
        img = rd.GetOutput()
        dims = img.GetDimensions()
        arr = vtk_to_numpy(img.GetPointData().GetScalars()).reshape(dims[1], dims[0], -1).copy()
        return img, arr

    main_img, m = read_arr(main_png)
    _, ins = read_arr(inset_png)
    mh = m.shape[0]
    ih, iw = ins.shape[:2]
    by0 = mh - (y0 + ih + border)
    bx0 = x0 - border
    m[by0:by0 + ih + 2 * border, bx0:bx0 + iw + 2 * border, :3] = 204
    m[by0 + border:by0 + border + ih, bx0 + border:bx0 + border + iw, :3] = ins[:, :, :3]
    vtk_arr = numpy_to_vtk(m.reshape(-1, m.shape[2]), deep=True)
    main_img.GetPointData().SetScalars(vtk_arr)
    wr = vtkPNGWriter()
    wr.SetFileName(main_png)
    wr.SetInputData(main_img)
    wr.Write()


def frames(run, first, last, label):
    from paraview.simple import (CSVReader, ColorBy, Contour, CreateLayout, CreateView, Delete,
                                 GetColorTransferFunction, GetScalarBar, Glyph, Hide,
                                 ProgrammableSource, SaveScreenshot, Show, Slice, Text)
    cps = checkpoints(run)
    current = cps[builtins.min(first, len(cps) - 1)][0]
    r = open_reader(current)
    os.makedirs(os.path.join(run, "frames"), exist_ok=True)

    rv = CreateView("RenderView")
    rv.OrientationAxesVisibility = 0
    rv.UseColorPaletteForBackground = 0
    rv.Background = [0.32, 0.34, 0.43]
    # Zoomed-in camera centered on the PID-held bubble (no main outline box).
    LO, L = domain(run)
    scale = L[1]/4.0
    focal = LO + L/2
    cam_dir = np.array([5.795554957734411, 4.7320508075688785, 5.795554957734411])
    view_up = [-0.35355339059327373, 0.8660254037844388, -0.35355339059327373]
    focal_zoom = focal + np.array([0.0, 0.48*scale, 0.0])
    rv.CameraFocalPoint = list(focal_zoom)
    rv.CameraPosition = list(focal_zoom + 0.14*scale*cam_dir)
    rv.CameraViewUp = view_up
    rv.CameraViewAngle = 30

    slc = Slice(Input=r)
    slc.SliceType = "Plane"
    slc.SliceType.Origin = list(focal)
    slc.SliceType.Normal = [0, 0, 1]
    slc_disp = Show(slc, rv)
    ColorBy(slc_disp, ("POINTS", "S03"))
    c_lut = GetColorTransferFunction("S03")
    c_lut.AutomaticRescaleRangeMode = "Never"
    c_lut.RGBPoints = [1e-2, 1, 1, 1, 1.0, 0, 0.3333333333333333, 1]
    c_lut.RescaleTransferFunction(1e-2, 1.0)
    c_lut.UseLogScale = 1
    c_lut.RescaleTransferFunction(1e-2, 1.0)
    slc_disp.SetScalarBarVisibility(rv, True)
    c_bar = GetScalarBar(c_lut, rv)
    c_bar.Title = "c"
    c_bar.ComponentTitle = ""
    c_bar.WindowLocation = "Lower Left Corner"
    c_bar.UseCustomLabels = 1
    c_bar.CustomLabels = [0.02, 0.05, 0.2, 0.5]
    c_bar.AutomaticLabelFormat = 0
    c_bar.LabelFormat = "%-#.2g"
    c_bar.RangeLabelFormat = "%-#.1e"

    bubble = Contour(Input=r, ContourBy=["POINTS", "S02"], Isosurfaces=[0.5])
    bubble_disp = Show(bubble, rv)
    bubble_disp.ColorArrayName = ["POINTS", ""]
    bubble_disp.AmbientColor = bubble_disp.DiffuseColor = [0, 1, 1]
    bubble_disp.Opacity = 0.5
    bubble_disp.BackfaceRepresentation = "Cull Frontface"

    slc.UpdatePipeline(time=cps[builtins.min(first, len(cps) - 1)][1])
    try:
        _np = slc.GetDataInformation().GetNumberOfPoints()
    except Exception:
        _np = 0
    stride = max(1, int(_np / 1200)) if _np > 0 else 50
    glyph = Glyph(Input=slc, GlyphType="Arrow")
    glyph.OrientationArray = ["POINTS", "Velocity"]
    glyph.ScaleArray = ["POINTS", "Velocity"]
    glyph.ScaleFactor = 0.045*scale
    glyph.GlyphMode = "Every Nth Point"
    glyph.Stride = stride
    glyph_disp = Show(glyph, rv)
    ColorBy(glyph_disp, ("POINTS", "Velocity", "Magnitude"))
    u_lut = GetColorTransferFunction("Velocity")
    u_lut.AutomaticRescaleRangeMode = "Never"
    u_lut.RGBPoints = [0, 1, 1, 1, 3, 1, 0, 0]
    u_lut.RescaleTransferFunction(0.0, 3.0)
    glyph_disp.SetScalarBarVisibility(rv, True)
    u_bar = GetScalarBar(u_lut, rv)
    u_bar.Title = "velocity magnitude"
    u_bar.ComponentTitle = ""
    u_bar.WindowLocation = "Upper Right Corner"
    for bar in (c_bar, u_bar):
        bar.TitleFontSize = 22
        bar.LabelFontSize = 20
        bar.ScalarBarLength = 0.28

    # Zoomed-out domain inset (no legends, with white outline).
    rv_in = CreateView("RenderView")
    rv_in.ViewSize = [220, 280]
    rv_in.OrientationAxesVisibility = 0
    rv_in.UseColorPaletteForBackground = 0
    rv_in.Background = [0.24, 0.26, 0.34]
    rv_in.CameraFocalPoint = list(focal)
    rv_in.CameraPosition = list(focal + 1.05*scale*cam_dir)
    rv_in.CameraViewUp = view_up
    rv_in.CameraViewAngle = 30

    def show_inset_outline(src):
        disp = Show(src, rv_in)
        disp.SetRepresentationType("Outline")
        disp.ColorArrayName = ["POINTS", ""]
        disp.AmbientColor = disp.DiffuseColor = [1, 1, 1]

    show_inset_outline(r)
    in_slc = Show(slc, rv_in)
    ColorBy(in_slc, ("POINTS", "S03"))
    in_slc.SetScalarBarVisibility(rv_in, False)
    in_bub = Show(bubble, rv_in)
    in_bub.ColorArrayName = ["POINTS", ""]
    in_bub.AmbientColor = in_bub.DiffuseColor = [0, 1, 1]
    in_bub.Opacity = 0.5
    in_bub.BackfaceRepresentation = "Cull Frontface"

    c_lut.UseLogScale = 0
    c_lut.RGBPoints = [1e-2, 1, 1, 1, 1.0, 0, 0.3333333333333333, 1]
    c_lut.RescaleTransferFunction(1e-2, 1.0)
    c_lut.UseLogScale = 1

    label_text = Text()
    label_disp = Show(label_text, rv)
    label_disp.WindowLocation = "Upper Left Corner"
    label_disp.FontSize = 26

    data_csv = CSVReader(FileName=[os.path.join(run, "data.csv")])
    post_csv = CSVReader(FileName=[os.path.join(run, "post.csv")])
    ymax = {"vel": chart_max(os.path.join(run, "post.csv"), "rise_velocity", 1.5),
            "mtc": chart_max(os.path.join(run, "data.csv"), "MTC", 0.2),
            "sh": chart_max(os.path.join(run, "data.csv"), "Sh", 40.0)}
    marker = ProgrammableSource(OutputDataSetType="vtkTable")

    def set_marker(t):
        marker.Script = (
            "import numpy as np\n"
            "output.RowData.append(np.array([{t}, {t}]), 'Time')\n"
            "output.RowData.append(np.array([0.0, {v}]), 'vel')\n"
            "output.RowData.append(np.array([0.0, {m}]), 'mtc')\n"
            "output.RowData.append(np.array([0.0, {s}]), 'sh')\n"
        ).format(t=t, v=ymax["vel"], m=ymax["mtc"], s=ymax["sh"])

    set_marker(0.0)
    marker.UpdatePipeline()

    t_end = builtins.max(T_END, math.ceil(cps[-1][1]))
    t_start = start_time(run)

    def chart(title, src, series, color, ymax, marker_series, bottom_title=""):
        ch = CreateView("XYChartView")
        ch.ChartTitle = title
        ch.ChartTitleFontSize = 30
        ch.ShowLegend = 0
        ch.LeftAxisUseCustomRange = 1
        ch.LeftAxisRangeMinimum, ch.LeftAxisRangeMaximum = 0.0, ymax
        ch.BottomAxisUseCustomRange = 1
        ch.BottomAxisRangeMinimum, ch.BottomAxisRangeMaximum = t_start, t_end
        ch.BottomAxisTitle = bottom_title
        ch.LeftAxisLabelFontSize = ch.BottomAxisLabelFontSize = 20
        ch.BottomAxisTitleFontSize = 22
        d = Show(src, ch, "XYChartRepresentation")
        d.UseIndexForXAxis = 0
        d.XArrayName = "Time"
        d.SeriesVisibility = [series]
        d.SeriesColor = [series] + [str(x) for x in color]
        d.SeriesLineThickness = [series, "2"]
        m = Show(marker, ch, "XYChartRepresentation")
        m.UseIndexForXAxis = 0
        m.XArrayName = "Time"
        m.SeriesVisibility = [marker_series]
        m.SeriesColor = [marker_series, "0.4", "0.4", "0.4"]
        m.SeriesLineThickness = [marker_series, "2"]
        return ch

    green, red = (0.3, 0.69, 0.29), (0.89, 0.1, 0.11)
    vel_chart = chart("Bubble rise velocity", post_csv, "rise_velocity", green, ymax["vel"], "vel")
    mtc_chart = chart("Mass transfer coefficient", data_csv, "MTC", red, ymax["mtc"], "mtc")
    sh_chart = chart("Sherwood number", data_csv, "Sh", green, ymax["sh"], "sh", "Time")

    # Render view on the left half; the three charts stacked 1:1:2 on the right.
    layout = CreateLayout("animation")
    layout.SplitHorizontal(0, 0.5)
    layout.AssignView(1, rv)
    layout.SplitVertical(2, 0.25)
    layout.AssignView(5, vel_chart)
    layout.SplitVertical(6, 1.0/3.0)
    layout.AssignView(13, mtc_chart)
    layout.AssignView(14, sh_chart)
    layout.SetSize(1618, 1000)

    # The programmable source's star import of VTK's numpy algorithms shadows
    # min/max in this namespace, hence builtins.min.
    for i in range(first, builtins.min(last, len(cps))):
        nek, t = cps[i]
        png = os.path.join(run, "frames", "frame_{:05d}.png".format(i))
        if os.path.exists(png):
            continue
        if nek != current:
            # A fresh reader per part: the Nek5000 reader keeps serving the old
            # part's data after a FileName change.
            old, r = r, open_reader(nek)
            slc.Input = r
            bubble.Input = r
            Hide(old, rv_in)
            show_inset_outline(r)
            Delete(old)
            current = nek
        set_marker(t)
        # Readable case name, "Eo0.25 Nk27", from the directory being rendered. It is
        # either a flat stage named "<study>_<mesh>" (the old render/Bo0.25-aurora_Nk27),
        # or <study>/<mesh> itself, or a stage inside the study named .anim-<mesh> (the
        # in-job watcher) or .rend-<mesh> (render-ckpts.sh, local-render.sh). Anything
        # else falls back to the caller's label.
        try:
            _base = os.path.basename(run.rstrip("/"))
            _m = re.search(r"(Bo[0-9.]+)-[A-Za-z0-9]+_(Nk[0-9]+)$", _base)
            if _m:
                _eo = "Eo" + _m.group(1)[2:]
                _name = "{} {}".format(_eo, _m.group(2))
            else:
                # real case dir: <study>/<mesh> e.g. Bo0.25-aurora/Nk27
                _study = os.path.basename(os.path.dirname(run.rstrip("/")))
                # the in-job watcher stages each frame in <study>/.anim-<mesh>, render-ckpts.sh in .rend-<mesh>
                _mesh = re.sub(r"^\.(anim|rend)-", "", os.path.basename(run.rstrip("/")))
                _eo = _study.split("-")[0]
                if _eo.startswith("Bo"):
                    _eo = "Eo" + _eo[2:]
                _name = "{} {}".format(_eo, _mesh) if _eo.startswith("Eo") else label
        except Exception:
            _name = label
        label_text.Text = "{}   t = {:.1f}".format(_name, t)
        rv.ViewTime = t
        rv_in.ViewTime = t
        tmp_main = png + ".tmp.png"
        tmp_in = png + ".inset.tmp.png"
        SaveScreenshot(tmp_main, layout, ImageResolution=[1618, 1000])
        SaveScreenshot(tmp_in, rv_in, ImageResolution=[220, 280])
        _composite_inset(tmp_main, tmp_in)
        os.remove(tmp_in)
        os.rename(tmp_main, png)
        print("frame {} {} t={:.4f}".format(os.path.basename(run), i, t), flush=True)


if __name__ == "__main__":
    mode, run = sys.argv[1], sys.argv[2]
    if mode == "post":
        post(run, int(sys.argv[3]), int(sys.argv[4]))
    elif mode == "merge":
        merge(run)
    elif mode == "frames":
        frames(run, int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
    else:
        sys.exit(__doc__)
