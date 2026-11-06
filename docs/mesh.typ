// The README mesh figure: the unit square adapted to a metric along a circle (docs/circle.jl, rendered with ParaView).
//     typst compile --format png --ppi 110 docs/mesh.typ docs/img/mesh.png
#set page(width: 17cm, height: auto, margin: 4pt, fill: white)
#set text(font: "STIX Two Text", size: 9pt)
#let zoom = (0.785, 0.815, 0.485, 0.515)                 // the window of circle_zoom.png
#let w = 8.1cm
#grid(columns: 2, column-gutter: 0.5cm,
  box(width: w, height: w, {
    image("img/circle_full.png", width: w)
    let (x0, x1, y0, y1) = zoom
    place(top + left, dx: x0 * w, dy: (1 - y1) * w, rect(width: (x1 - x0) * w, height: (y1 - y0) * w,
      stroke: 1pt + rgb("#cc0000")))
  }),
  box(width: w, height: w, {
    image("img/circle_zoom.png", width: w)
    place(top + left, rect(width: w, height: w, stroke: 1pt + rgb("#cc0000")))
  }),
)
