"""README banner: density (top half) and the adapted mesh (bottom half, mirrored), 3:1, transparent background.

    pvpython docs/banner.py VTU PNG THEME [X0 W LO HI EDGE PX]

THEME light or dark sets the colour of the mesh edges for GitHub's themes. Colormap: docs/data/tango.json. The frame
is [X0, X0 + W] x [-W/6, W/6]. See docs/banner.sh.
"""
import pathlib
import sys
from paraview.simple import (Calculator, ColorBy, CreateView, GetColorTransferFunction, ImportPresets, SaveScreenshot,
                             Show, XMLUnstructuredGridReader)

vtu, png, theme = sys.argv[1:4]
opt = [float(a) for a in sys.argv[4:]] + [None] * 6
d = [-4.5, 48.0, 0.0, 5.2, 1.6, 3000]
x0, w, lo, hi, edge, px = [o if o is not None else v for o, v in zip(opt[:6], d)]
px, hw = int(px), w / 6
color = {"light": "#2e3436", "dark": "#d1d7e0"}[theme]
rgb = [int(color[i:i + 2], 16) / 255 for i in (1, 3, 5)]

ImportPresets(str(pathlib.Path(__file__).resolve().parent / "data" / "tango.json"))
view = CreateView("RenderView")
view.ViewSize = [px, px // 3]
view.OrientationAxesVisibility = 0
view.UseColorPaletteForBackground = 0
view.Background = [1.0, 1.0, 1.0]

reader = XMLUnstructuredGridReader(FileName=[vtu])
top = Show(reader, view)
top.Representation = "Surface"
ColorBy(top, ("POINTS", "density"))
lut = GetColorTransferFunction("density")
lut.ApplyPreset("Tango", True)
lut.AutomaticRescaleRangeMode = "Never"
lut.Discretize = 0                       # no banding from the lookup table
lut.RescaleTransferFunction(lo, hi)
top.Ambient, top.Diffuse = 1.0, 0.0
top.SetScalarBarVisibility(view, False)

mirror = Calculator(Input=reader, CoordinateResults=1, ResultArrayName="c", Function="coordsX*iHat-coordsY*jHat")
bot = Show(mirror, view)
bot.Representation = "Wireframe"
ColorBy(bot, None)
bot.AmbientColor = bot.DiffuseColor = rgb
bot.LineWidth = edge
bot.Ambient, bot.Diffuse = 1.0, 0.0

cx = x0 + w / 2
view.CameraPosition, view.CameraFocalPoint, view.CameraViewUp = [cx, 0, 10], [cx, 0, 0], [0, 1, 0]
view.CameraParallelProjection = 1
view.CameraParallelScale = hw
SaveScreenshot(png, view, ImageResolution=view.ViewSize, TransparentBackground=1)
