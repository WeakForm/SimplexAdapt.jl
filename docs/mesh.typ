// The README mesh figure: the unit square adapted to a metric along a circle (docs/circle.jl, rendered with
// docs/render.py), for GitHub's light and dark themes on a transparent background:
//     typst compile --format png --ppi 110 --input theme=light docs/mesh.typ docs/img/mesh-light.png
//     typst compile --format png --ppi 110 --input theme=dark docs/mesh.typ docs/img/mesh-dark.png
#let theme = sys.inputs.at("theme", default: "light")
#let frame = if theme == "dark" { rgb("#ef2929") } else { rgb("#cc0000") }   // Tango scarlet
#set page(width: 17cm, height: auto, margin: 4pt, fill: none)
#let zoom = (0.785, 0.815, 0.485, 0.515)                 // the window of circle-zoom-*.png
#let w = 8.1cm
#grid(columns: 2, column-gutter: 0.5cm,
  box(width: w, height: w, {
    image("img/circle-full-" + theme + ".png", width: w)
    let (x0, x1, y0, y1) = zoom
    place(top + left, dx: x0 * w, dy: (1 - y1) * w, rect(width: (x1 - x0) * w, height: (y1 - y0) * w,
      stroke: 1pt + frame))
  }),
  box(width: w, height: w, {
    image("img/circle-zoom-" + theme + ".png", width: w)
    place(top + left, rect(width: w, height: w, stroke: 1pt + frame))
  }),
)
