"""Render frames and encode an animation from 3D-pid isoSurface (.vtu) files.

  pvbatch animate_iso.py frames <run dir> [first] [last] [label]
      Render isoSurface dumps first..last-1 -> <run dir>/frames/frame_<i>.png
  python3 animate_iso.py encode <run dir> [fps]
      Encode <run dir>/frames/frame_%05d.png -> <run dir>/animation.mp4, by
      default at one time unit per second (1/isoInterval, from the dumps' times)

Uses isoSlice_fld_00_*.vtu (z = 0 plane) and isoBubble_fld_00_*.vtu (cls = 0.5),
plus data.csv for the rise velocity (rise_v), MTC and Sh charts, so no volume
checkpoints or post.csv are needed. Set ANIMATE_SPECIES=c<Sc> to plot another
species scalar instead of c.
"""
import builtins
import csv
import glob
import math
import os
import re
import subprocess
import sys

T_END = 30.0
DEFAULT_FPS = 20   # only if the dumps' times cannot tell (see frame_rate())


def _vtu_time(path):
    """Read TimeValue from a VTU file's ASCII FieldData header."""
    with open(path, "rb") as f:
        head = f.read(4096).decode("ascii", errors="ignore")
    m = re.search(r'Name="TimeValue"[^>]*>\s*([0-9eE.+\-]+)', head)
    if m:
        return float(m.group(1))
    return 0.0


def iso_dumps(run):
    """Return sorted list of (slice_vtu, bubble_vtu, time) in <run>."""
    slices = sorted(glob.glob(os.path.join(run, "isoSlice_fld_00_[0-9][0-9][0-9][0-9][0-9].vtu")))
    out = []
    for slc in slices:
        tag = os.path.basename(slc)[len("isoSlice_fld_00_"):-len(".vtu")]
        bub = os.path.join(run, "isoBubble_fld_00_{}.vtu".format(tag))
        if os.path.exists(bub):
            out.append((slc, bub, _vtu_time(slc)))
    if not out:
        raise RuntimeError("{}: no matching isoSlice_fld_00_*.vtu / isoBubble_fld_00_*.vtu pairs".format(run))
    return out


def domain_from_slice(slice_vtu):
    """Infer (lo, size) of the 3D domain from the z = 0 slice VTU (x and z are symmetric)."""
    import numpy as np
    from paraview.simple import Delete, XMLUnstructuredGridReader
    r = XMLUnstructuredGridReader(FileName=[slice_vtu])
    r.UpdatePipeline()
    b = r.GetDataInformation().GetBounds()  # (xmin, xmax, ymin, ymax, zmin, zmax)
    Delete(r)
    lo = np.array([b[0], b[2], b[0]], dtype=np.float64)
    hi = np.array([b[1], b[3], b[1]], dtype=np.float64)
    return lo, hi - lo


def start_time(run):
    try:
        with open(os.path.join(run, "data.csv")) as f:
            first = next(csv.DictReader(f), None)
        return float(math.floor(float(first["Time"]))) if first else 0.0
    except (OSError, KeyError, TypeError, ValueError):
        return 0.0


def chart_max(path, column, default, tmin=0.0):
    try:
        with open(path) as f:
            values = [float(r[column]) for r in csv.DictReader(f) if float(r["Time"]) > tmin]
    except (OSError, KeyError, ValueError):
        return default
    top = builtins.max(values) if values else default
    if top <= 0:
        return default
    if 0.1 * default <= top <= 2.5 * default:
        return default
    step = 10.0 ** math.floor(math.log10(top))
    return math.ceil(1.1 * top / step) * step


def _composite_inset(main_png, inset_png, x0=14, y0=14, border=2):
    """Overlay the zoomed-out domain inset in the bottom-right corner of the 3D panel."""
    from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
    from vtkmodules.vtkIOImage import vtkPNGReader, vtkPNGWriter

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
    # Bottom-right corner of the left half (main 3D panel is half of 1618px = 809px)
    panel_w = m.shape[1] // 2
    bx0 = panel_w - (x0 + iw + border)
    by0 = y0 - border
    m[by0:by0 + ih + 2 * border, bx0:bx0 + iw + 2 * border, :3] = 204
    m[by0 + border:by0 + border + ih, bx0 + border:bx0 + border + iw, :3] = ins[:, :, :3]
    vtk_arr = numpy_to_vtk(m.reshape(-1, m.shape[2]), deep=True)
    main_img.GetPointData().SetScalars(vtk_arr)
    wr = vtkPNGWriter()
    wr.SetFileName(main_png)
    wr.SetInputData(main_img)
    wr.Write()


def frames(run, first=0, last=None, label=None):
    import numpy as np
    from paraview.simple import (Box, CSVReader, ColorBy, CreateLayout, CreateView,
                                 GetColorTransferFunction, GetScalarBar, Glyph,
                                 ProgrammableSource, SaveScreenshot, Show, Text,
                                 XMLUnstructuredGridReader)
    dumps = iso_dumps(run)
    if last is None:
        last = len(dumps)
    if label is None:
        label = os.path.basename(os.path.abspath(run))

    species = os.environ.get("ANIMATE_SPECIES", "c")
    os.makedirs(os.path.join(run, "frames"), exist_ok=True)

    slc0, bub0, t0 = dumps[builtins.min(first, len(dumps) - 1)]
    LO, L = domain_from_slice(slc0)
    scale = L[1] / 4.0
    focal = LO + L / 2.0
    cam_dir = np.array([5.795554957734411, 4.7320508075688785, 5.795554957734411])
    view_up = [-0.35355339059327373, 0.8660254037844388, -0.35355339059327373]
    focal_zoom = focal + np.array([0.0, 0.48 * scale, 0.0])

    rv = CreateView("RenderView")
    rv.OrientationAxesVisibility = 0
    rv.UseColorPaletteForBackground = 0
    rv.Background = [0.32, 0.34, 0.43]
    rv.CameraFocalPoint = list(focal_zoom)
    rv.CameraPosition = list(focal_zoom + 0.14 * scale * cam_dir)
    rv.CameraViewUp = view_up
    rv.CameraViewAngle = 30

    slc = XMLUnstructuredGridReader(FileName=[slc0])
    slc.UpdatePipeline()
    slc_disp = Show(slc, rv)
    ColorBy(slc_disp, ("POINTS", species))
    c_lut = GetColorTransferFunction(species)
    c_lut.AutomaticRescaleRangeMode = "Never"
    c_lut.RGBPoints = [1e-2, 1, 1, 1, 1.0, 0, 0.3333333333333333, 1]
    c_lut.RescaleTransferFunction(1e-2, 1.0)
    c_lut.UseLogScale = 1
    c_lut.RescaleTransferFunction(1e-2, 1.0)
    slc_disp.SetScalarBarVisibility(rv, True)
    c_bar = GetScalarBar(c_lut, rv)
    c_bar.Title = species
    c_bar.ComponentTitle = ""
    c_bar.WindowLocation = "Lower Left Corner"
    c_bar.UseCustomLabels = 1
    c_bar.CustomLabels = [0.02, 0.05, 0.2, 0.5]
    c_bar.AutomaticLabelFormat = 0
    c_bar.LabelFormat = "%-#.2g"
    c_bar.RangeLabelFormat = "%-#.1e"

    bubble = XMLUnstructuredGridReader(FileName=[bub0])
    bubble.UpdatePipeline()
    bubble_disp = Show(bubble, rv)
    bubble_disp.ColorArrayName = ["POINTS", ""]
    bubble_disp.AmbientColor = bubble_disp.DiffuseColor = [0, 1, 1]
    bubble_disp.Opacity = 0.5
    bubble_disp.BackfaceRepresentation = "Follow Frontface"

    _np = slc.GetDataInformation().GetNumberOfPoints()
    stride = max(1, int(_np / 1200)) if _np > 0 else 50
    glyph = Glyph(Input=slc, GlyphType="Arrow")
    glyph.OrientationArray = ["POINTS", "velocity"]
    glyph.ScaleArray = ["POINTS", "velocity"]
    glyph.ScaleFactor = 0.045 * scale
    glyph.GlyphMode = "Every Nth Point"
    glyph.Stride = stride
    glyph_disp = Show(glyph, rv)
    ColorBy(glyph_disp, ("POINTS", "velocity", "Magnitude"))
    u_lut = GetColorTransferFunction("velocity")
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
    rv_in.CameraPosition = list(focal + 1.05 * scale * cam_dir)
    rv_in.CameraViewUp = view_up
    rv_in.CameraViewAngle = 30

    box = Box(XLength=float(L[0]), YLength=float(L[1]), ZLength=float(L[2]), Center=list(focal))
    box_disp = Show(box, rv_in)
    box_disp.SetRepresentationType("Outline")
    box_disp.ColorArrayName = ["POINTS", ""]
    box_disp.AmbientColor = box_disp.DiffuseColor = [1, 1, 1]

    in_slc = Show(slc, rv_in)
    ColorBy(in_slc, ("POINTS", species))
    in_slc.SetScalarBarVisibility(rv_in, False)
    in_bub = Show(bubble, rv_in)
    in_bub.ColorArrayName = ["POINTS", ""]
    in_bub.AmbientColor = in_bub.DiffuseColor = [0, 1, 1]
    in_bub.Opacity = 0.5
    in_bub.BackfaceRepresentation = "Follow Frontface"

    c_lut.UseLogScale = 0
    c_lut.RGBPoints = [1e-2, 1, 1, 1, 1.0, 0, 0.3333333333333333, 1]
    c_lut.RescaleTransferFunction(1e-2, 1.0)
    c_lut.UseLogScale = 1

    label_text = Text()
    label_disp = Show(label_text, rv)
    label_disp.WindowLocation = "Upper Left Corner"
    label_disp.FontSize = 26

    csv_name = "data.csv" if species == "c" else "data-{}.csv".format(species)
    csv_path = os.path.join(run, csv_name)
    data_csv = CSVReader(FileName=[csv_path])
    ymax = {
        "vel": chart_max(csv_path, "rise_v", 1.5),
        "mtc": chart_max(csv_path, "MTC", 0.2),
        "sh": chart_max(csv_path, "Sh", 40.0),
    }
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

    t_start = start_time(run)
    t_end = builtins.max(dumps[-1][2], t_start + 0.01)
    if dumps[-1][2] > 1.0:
        t_end = builtins.max(T_END, math.ceil(dumps[-1][2]))

    def chart(title, src, series, color, ymax_val, marker_series, bottom_title=""):
        ch = CreateView("XYChartView")
        ch.ChartTitle = title
        ch.ChartTitleFontSize = 30
        ch.ShowLegend = 0
        ch.LeftAxisUseCustomRange = 1
        ch.LeftAxisRangeMinimum, ch.LeftAxisRangeMaximum = 0.0, ymax_val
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
    vel_chart = chart("Bubble rise velocity", data_csv, "rise_v", green, ymax["vel"], "vel")
    mtc_chart = chart("Mass transfer coefficient", data_csv, "MTC", red, ymax["mtc"], "mtc")
    sh_chart = chart("Sherwood number", data_csv, "Sh", green, ymax["sh"], "sh", "Time")

    layout = CreateLayout("animation")
    layout.SplitHorizontal(0, 0.5)
    layout.AssignView(1, rv)
    layout.SplitVertical(2, 0.25)
    layout.AssignView(5, vel_chart)
    layout.SplitVertical(6, 1.0 / 3.0)
    layout.AssignView(13, mtc_chart)
    layout.AssignView(14, sh_chart)
    layout.SetSize(1618, 1000)

    for i in range(first, builtins.min(last, len(dumps))):
        slc_fn, bub_fn, t = dumps[i]
        png = os.path.join(run, "frames", "frame_{:05d}.png".format(i))
        if os.path.exists(png):
            continue
        slc.FileName = [slc_fn]
        bubble.FileName = [bub_fn]
        slc.UpdatePipeline()
        bubble.UpdatePipeline()
        set_marker(t)
        label_text.Text = "{}   t = {:.2f}".format(label, t)
        tmp_main = png + ".tmp.png"
        tmp_in = png + ".inset.tmp.png"
        SaveScreenshot(tmp_main, layout, ImageResolution=[1618, 1000])
        SaveScreenshot(tmp_in, rv_in, ImageResolution=[220, 280])
        _composite_inset(tmp_main, tmp_in)
        os.remove(tmp_in)
        os.rename(tmp_main, png)
        print("frame {} {} t={:.4f}".format(os.path.basename(run), i, t), flush=True)


def frame_rate(run):
    """Frames per second that play one time unit per second: 1/(median spacing of
    the isoSurface dumps' times), i.e. 1/isoInterval; DEFAULT_FPS if it cannot tell."""
    try:
        times = [t for _, _, t in iso_dumps(run)]
    except RuntimeError:
        return DEFAULT_FPS
    gaps = sorted(b - a for a, b in zip(times, times[1:]) if b > a)
    return float("{:.4g}".format(1.0 / gaps[len(gaps) // 2])) if gaps else DEFAULT_FPS


def encode(run, fps=None):
    if fps is None:
        fps = frame_rate(run)
    out = os.path.join(run, "animation.mp4")
    cmd = [
        "ffmpeg", "-hide_banner", "-loglevel", "error", "-y",
        "-framerate", "{:g}".format(fps),
        "-i", os.path.join(run, "frames", "frame_%05d.png"),
        "-c:v", "libx264", "-pix_fmt", "yuv420p", "-crf", "18",
        out,
    ]
    subprocess.run(cmd, check=True)
    print("{} ({:g} fps)".format(out, fps))


if __name__ == "__main__":
    if len(sys.argv) < 3:
        sys.exit(__doc__)
    mode, run = sys.argv[1], sys.argv[2]
    if mode == "frames":
        first = int(sys.argv[3]) if len(sys.argv) > 3 else 0
        last = int(sys.argv[4]) if len(sys.argv) > 4 else None
        label = sys.argv[5] if len(sys.argv) > 5 else None
        frames(run, first, last, label)
    elif mode == "encode":
        fps = float(sys.argv[3]) if len(sys.argv) > 3 else None
        encode(run, fps)
    else:
        sys.exit(__doc__)
