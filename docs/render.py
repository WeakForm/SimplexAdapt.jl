"""pvpython render.py VTK PNG X0 X1 Y0 Y1 WIDTH COLOR: the mesh edges in the window, line width WIDTH, colour COLOR
(hex), on a transparent background."""
import sys
from paraview.simple import CreateView, LegacyVTKReader, SaveScreenshot, Show
vtk, png, x0, x1, y0, y1, width, color = sys.argv[1], sys.argv[2], *map(float, sys.argv[3:8]), sys.argv[8]
view = CreateView("RenderView")
view.OrientationAxesVisibility = 0
d = Show(LegacyVTKReader(FileNames=[vtk]), view)
d.SetRepresentationType("Wireframe")
d.AmbientColor = d.DiffuseColor = [int(color[i:i + 2], 16) / 255 for i in (1, 3, 5)]
d.LineWidth = width
d.Ambient, d.Diffuse = 1.0, 0.0
cx, cy, w = (x0 + x1) / 2, (y0 + y1) / 2, max(x1 - x0, y1 - y0)
view.CameraPosition, view.CameraFocalPoint, view.CameraViewUp = [cx, cy, 10], [cx, cy, 0], [0, 1, 0]
view.CameraParallelProjection = 1
view.CameraParallelScale = w / 2
SaveScreenshot(png, view, ImageResolution=[900, 900], TransparentBackground=1)
