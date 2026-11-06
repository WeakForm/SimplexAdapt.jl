"""pvpython render.py VTK PNG X0 X1 Y0 Y1: the mesh edges on light Aluminium in the window."""
import sys
from paraview.simple import CreateView, LegacyVTKReader, SaveScreenshot, Show
vtk, png, x0, x1, y0, y1 = sys.argv[1], sys.argv[2], *map(float, sys.argv[3:7])
view = CreateView("RenderView")
view.OrientationAxesVisibility = 0
view.UseColorPaletteForBackground = 0
view.Background = [1, 1, 1]
d = Show(LegacyVTKReader(FileNames=[vtk]), view)
d.SetRepresentationType("Surface With Edges")
d.AmbientColor = d.DiffuseColor = [0.933, 0.933, 0.925]
d.EdgeColor = [0.180, 0.204, 0.212]
d.LineWidth = float(sys.argv[7]) if len(sys.argv) > 7 else 1.0
d.Ambient, d.Diffuse = 1.0, 0.0
cx, cy, w = (x0 + x1) / 2, (y0 + y1) / 2, max(x1 - x0, y1 - y0)
view.CameraPosition, view.CameraFocalPoint, view.CameraViewUp = [cx, cy, 10], [cx, cy, 0], [0, 1, 0]
view.CameraParallelProjection = 1
view.CameraParallelScale = w / 2
SaveScreenshot(png, view, ImageResolution=[1200, 1200])
