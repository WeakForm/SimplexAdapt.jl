// The README benchmark figure: SimplexAdapt against avro on identical inputs (docs/data, see README.md), for GitHub's
// light and dark themes on a transparent background:
//     typst compile --format svg --input theme=light docs/benchmark.typ docs/img/benchmark-light.svg
//     typst compile --format svg --input theme=dark docs/benchmark.typ docs/img/benchmark-dark.svg
#import "@preview/lilaq:0.6.0" as lq
#let dark = sys.inputs.at("theme", default: "light") == "dark"
// GitHub's text colours and grey lines; Tango sky blue, chameleon and scarlet, lighter shades on the dark theme
#let fg = if dark { rgb("#e6edf3") } else { rgb("#1f2328") }
#let gridc = if dark { rgb("#3d444d") } else { rgb("#d1d9e0") }
#let colors = if dark { (rgb("#729fcf"), rgb("#8ae234"), rgb("#ef2929")) } else {
  (rgb("#3465a4"), rgb("#73d216"), rgb("#cc0000"))
}
#set page(width: 17cm, height: auto, margin: 4pt, fill: none)
#set text(font: "STIX Two Text", size: 9pt, fill: fg)
#set line(stroke: fg)
#show: lq.set-spine(stroke: (paint: fg, thickness: 0.5pt, cap: "square"))
#show: lq.set-tick(stroke: fg)
#show: lq.set-grid(stroke: 0.5pt + gridc)
#show math.equation: set text(font: "STIX Two Math")
#show lq.selector(lq.title): set text(font: "Roboto", stretch: 75%)

#let num(s) = if s == "" { none } else { float(s) }
#let runs = (2, 3, 4).map(d => csv("data/adapters_d" + str(d) + ".csv", row-type: dictionary))
#let series(key, avro: false) = runs.enumerate().map(((i, r)) => {
  let rows = if avro { r.filter(x => x.avro_status == "ok") } else { r }
  let c = colors.at(i)
  let dash = if avro { "dashed" } else { "solid" }
  lq.plot(rows.map(x => num(x.in_cells)), rows.map(x => num(x.at(key))), color: c, mark-size: 3pt,
    mark: if avro { "s" } else { "o" }, stroke: (paint: c, thickness: 0.8pt, dash: dash),
    label: if avro { [avro, $d = #(i + 2)$] } else { [SimplexAdapt, $d = #(i + 2)$] })
})
#let panel(..args) = lq.diagram(width: 100%, height: 5cm, xscale: "log", xlabel: [input cells], legend: none, ..args)
#let swatch(paint, dash: "solid") = box(width: 1.6em, height: 0.6em,
  place(horizon, line(length: 1.6em, stroke: (paint: paint, thickness: 1pt, dash: dash))))

#grid(columns: (1fr, 1fr), column-gutter: 12pt,
  panel(title: [time per adaptation], yscale: "log", ylabel: [time [s]],
    ..series("sa_time"), ..series("avro_time", avro: true)),
  panel(title: [conformity: edges of length $[1 \/ sqrt(2), sqrt(2)]$ in the metric], ylabel: [fraction],
    ylim: (0.75, 1), ..series("sa_qunit"), ..series("avro_qunit", avro: true)),
)
#align(center, text(8pt, {
  swatch(fg); [ SimplexAdapt (circles)] ; h(1.2em); swatch(fg, dash: "dashed"); [ avro (squares)]; h(2em)
  for (i, c) in colors.enumerate() { box(width: 0.8em, height: 0.8em, fill: c); [ $d = #(i + 2)$]; h(1em) }
}))
