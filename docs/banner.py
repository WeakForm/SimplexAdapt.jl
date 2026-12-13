"""README banner: Mach 10 flow around an Orion-like capsule (docs/banner.jl), 3:1, transparent background.

    pvpython docs/banner.py VTU PNG THEME [AZIMUTH ELEVATION SCALE FX FY SPP]

The flow is axisymmetric, so every half plane through the axis carries the same solution. The banner lays the meridian
plane flat and looks at it from upstream and above, in a parallel projection: the density on the far half, the adapted
mesh on the near half, and the capsule, revolved about the axis, on the plane. The camera looks at (FX, FY, 0) from an
azimuth AZIMUTH (degrees from the axis) and an elevation ELEVATION above the plane; SCALE is half the height of the
banner in units of the capsule's diameter. THEME light or dark sets the colours of the near half and its edges for
GitHub's themes. Colormap: docs/data/tango.json. See docs/banner.sh.

The near half shows the size of its cells, h = √(2 × area), as a grey scale on log h over the whole range of sizes,
from black at the smallest to white at the largest (reversed in the dark theme), with the mesh edges faintly over it.

Renders with the same camera: ParaView's path tracer renders the scene with the plane in white (SPP samples per pixel),
lit by a dim environment and a key light from the upper left, for the capsule and the shading of the plane. The
rasterizer renders, unlit and at three times the size: the colours of the plane, the mesh edges (the capsule hides
those behind it), the plane on its own and the silhouette of the scene. Averaged down to the banner's size, the colours
of the plane times its shading replace the plane in the path-traced image, the edges are blended over it, and the
silhouette is the alpha channel (the path tracer's own is noisy).
"""
import pathlib
import sys
import tempfile

import numpy as np
from paraview.simple import (AddLight, AxisAlignedReflect, Calculator, CellSize, Clip, ColorBy, CreateView, Delete,
                             ExtractSurface, FeatureEdges, GetColorTransferFunction, ImportPresets, RotationalExtrusion,
                             SaveScreenshot, Show, XMLUnstructuredGridReader)
from vtkmodules.util.numpy_support import numpy_to_vtk, vtk_to_numpy
from vtkmodules.vtkCommonDataModel import vtkImageData
from vtkmodules.vtkIOImage import vtkPNGReader, vtkPNGWriter

vtu, png, theme = sys.argv[1:4]
opt = [float(a) for a in sys.argv[4:]] + [None] * 6
azimuth, elevation, scale, fx, fy, spp = [o if o is not None else v for o, v in
                                          zip(opt[:6], [35.0, 22.0, 0.5, 0.9, -0.1, 64])]
W, H, SS = 3000, 1000, 3                        # banner size (pixels), oversampling of the rasterized renders
THEME = {"light": {"background": [1.0, 1.0, 1.0], "fine": [0.0] * 3, "coarse": [1.0] * 3, "edge": [0.18, 0.20, 0.21]},
         "dark": {"background": [0.05, 0.07, 0.09], "fine": [1.0] * 3, "coarse": [0.0] * 3,
                  "edge": [0.82, 0.84, 0.88]}}[theme]
GREY = [0.73, 0.74, 0.71]                       # Tango Aluminium, the capsule
EDGE, EDGE_OPACITY = 1.6, 0.3                   # edge width in pixels of the oversampled render, opacity of the edges
AMBIENT, KEY, KEY_RADIUS = 0.35, 0.8, 0.03      # environment light, key light and its radius (soft shadows)

a, e = np.radians(azimuth), np.radians(elevation)
direction = np.array([np.cos(e) * np.cos(a), np.cos(e) * np.sin(a), -np.sin(e)])
focus = np.array([fx, fy, 0.0])


def view(size, background):
    v = CreateView("RenderView")
    v.ViewSize = size
    v.OrientationAxesVisibility = 0
    v.UseColorPaletteForBackground = 0
    v.Background = background
    v.CameraParallelProjection = 1
    cam = v.GetActiveCamera()
    cam.SetFocalPoint(*focus)
    cam.SetPosition(*(focus - 20 * direction))
    cam.SetViewUp(0, 0, 1)
    cam.SetParallelScale(scale)
    return v


def solid(src, v, color, lit=True):
    s = Show(src, v)
    s.ColorArrayName = ["POINTS", ""]
    s.AmbientColor = s.DiffuseColor = color
    if not lit:
        s.Ambient, s.Diffuse = 1.0, 0.0
    return s


def recolor(s, color):
    s.AmbientColor = s.DiffuseColor = color


reader = XMLUnstructuredGridReader(FileName=[vtu])                           # x axial, y = r radial
near = AxisAlignedReflect(Input=reader, PlaneMode="Y Min", CopyInput=0)       # the near half, y < 0
# the capsule above the plane: the wall edges of the section, (x, r) -> (r, 0, x), revolved by 180° about z, then
# (x, y, z) -> (z, x, y), which puts the axis back on x and the revolved half at z ≥ 0 (the half below the plane
# would show past the plane's upstream edge)
wall = Clip(Input=FeatureEdges(Input=ExtractSurface(Input=reader), FeatureEdges=0, NonManifoldEdges=0),
            ClipType="Box", Invert=1)
wall.ClipType.Position, wall.ClipType.Length = [-0.01, 0.001, -1], [0.69, 0.52, 2]
wall = Calculator(Input=ExtractSurface(Input=wall), CoordinateResults=1, Function="coordsY*iHat+coordsX*kHat")
body = RotationalExtrusion(Input=wall, Angle=180, Resolution=180)
body = Calculator(Input=body, CoordinateResults=1, Function="coordsZ*iHat+coordsX*jHat+coordsY*kHat")

tmp = pathlib.Path(tempfile.mkdtemp())

# path traced: the capsule, and the shading of the white plane
v = view([W, H], THEME["background"])
v.EnableRayTracing = 1
v.BackEnd = "OSPRay pathtracer"
v.SamplesPerPixel = int(spp)
v.Denoise = 1
v.Shadows = 1
v.Backgroundmode = "Both"                       # the backplate is the page colour, the environment lights the scene
v.EnvironmentalBG = [AMBIENT] * 3
v.UseGradientEnvironmentalBG = 0
v.UseLight = 0                                  # no light kit: the environment and the key light
right = np.cross(direction, [0, 0, 1])
toward = -0.8 * right / np.linalg.norm(right) + np.array([0, 0, 1]) - 0.5 * direction   # upper left, a little in front
light = AddLight(view=v)
light.Coords = "Scene"
light.Type = "Directional"
light.FocalPoint = list(focus)
light.Position = list(focus + 10 * toward / np.linalg.norm(toward))
light.Intensity = KEY
light.Radius = KEY_RADIUS                       # soft shadows
solid(reader, v, [1.0, 1.0, 1.0])
solid(near, v, [1.0, 1.0, 1.0])
solid(body, v, GREY).Specular = 0.4
SaveScreenshot(str(tmp / "surfaces.png"), v, ImageResolution=[W, H])
Delete(v)

# rasterized, unlit: the colours of the plane (on black, the capsule black in front of it), the plane on its own (black
# on white, the capsule white), the mesh edges (black on white, the capsule white) and the silhouette (black on white)
ImportPresets(str(pathlib.Path(__file__).resolve().parent / "data" / "tango.json"))
v = view([SS * W, SS * H], [0.0, 0.0, 0.0])
far = Show(reader, v)
ColorBy(far, ("POINTS", "density"))
far.SetScalarBarVisibility(v, False)
far.Ambient, far.Diffuse = 1.0, 0.0
lut = GetColorTransferFunction("density")
lut.ApplyPreset("Tango", True)
lut.AutomaticRescaleRangeMode = "Never"
lut.Discretize = 0                              # no banding from the lookup table
lut.RescaleTransferFunction(0.0, 6.5)           # ρ∞ = 1; 5.7 behind the normal shock, 6.4 at the stagnation point
size = CellSize(Input=near, ComputeArea=1, ComputeLength=0, ComputeVolume=0, ComputeVertexCount=0)
size = Calculator(Input=size, AttributeType="Cell Data", ResultArrayName="logh", Function="log10(sqrt(2*Area))")
size.UpdatePipeline()
lo, hi = size.CellData["logh"].GetRange()
sizes = Show(size, v)
ColorBy(sizes, ("CELLS", "logh"))
sizes.SetScalarBarVisibility(v, False)
sizes.Ambient, sizes.Diffuse = 1.0, 0.0
grey = GetColorTransferFunction("logh")
grey.AutomaticRescaleRangeMode = "Never"
grey.RGBPoints = [lo, *THEME["fine"], hi, *THEME["coarse"]]
capsule = solid(body, v, [0.0, 0.0, 0.0], lit=False)
SaveScreenshot(str(tmp / "plane.png"), v, ImageResolution=[SS * W, SS * H])
far.Visibility = sizes.Visibility = 0
v.Background = [1.0, 1.0, 1.0]
recolor(capsule, [1.0, 1.0, 1.0])
plane = [solid(reader, v, [0.0] * 3, lit=False), solid(near, v, [0.0] * 3, lit=False)]
SaveScreenshot(str(tmp / "planeonly.png"), v, ImageResolution=[SS * W, SS * H])
plane[0].Visibility = 0
plane[1].Representation = "Wireframe"
plane[1].LineWidth = EDGE
SaveScreenshot(str(tmp / "edges.png"), v, ImageResolution=[SS * W, SS * H])
plane[0].Visibility, plane[1].Representation = 1, "Surface"
recolor(capsule, [0.0, 0.0, 0.0])
SaveScreenshot(str(tmp / "silhouette.png"), v, ImageResolution=[SS * W, SS * H])


def load(name):
    r = vtkPNGReader()
    r.SetFileName(str(tmp / name))
    r.Update()
    nx, ny, _ = r.GetOutput().GetDimensions()
    return vtk_to_numpy(r.GetOutput().GetPointData().GetScalars()).reshape(ny, nx, -1)[..., :3].astype(float) / 255


def average(a):                                 # SS times the size -> the banner's size
    return a.reshape(H, SS, W, SS, -1).mean(axis=(1, 3))


def coverage(name):                             # black on white -> fraction covered per pixel
    return average(1 - load(name)[..., :1])


surfaces, alpha, covered = load("surfaces.png"), coverage("silhouette.png"), coverage("planeonly.png")
# the shading of the plane: its brightness in the path-traced image relative to its brightest parts. The colours of the
# plane are averaged with black outside it, so they are already weighted by its coverage.
lum = surfaces.mean(axis=-1, keepdims=True)
shade = np.clip(lum / np.percentile(lum[covered[..., 0] > 0.99], 99), 0, 1)
rgb = (1 - covered) * surfaces + average(load("plane.png")) * shade
edge = EDGE_OPACITY * coverage("edges.png")
rgb = (1 - edge) * rgb + edge * np.array(THEME["edge"])
out = np.concatenate([rgb, alpha], axis=-1)
img = vtkImageData()
img.SetDimensions(W, H, 1)
img.GetPointData().SetScalars(numpy_to_vtk(np.round(255 * out.reshape(-1, 4)).astype(np.uint8)))
w = vtkPNGWriter()
w.SetFileName(png)
w.SetInputData(img)
w.Write()
