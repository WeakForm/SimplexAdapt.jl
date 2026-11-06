// The README benchmark figure: SimplexAdapt against avro on identical inputs (docs/data, see README.md).
//     typst compile --format svg docs/benchmark.typ docs/img/benchmark.svg
#import "@preview/lilaq:0.6.0" as lq
#set page(width: 17cm, height: auto, margin: 4pt, fill: white)
#set text(font: "STIX Two Text", size: 9pt)
#show math.equation: set text(font: "STIX Two Math")
#show lq.selector(lq.title): set text(font: "Roboto", stretch: 75%)

#let num(s) = if s == "" { none } else { float(s) }
#let colors = (rgb("#3465a4"), rgb("#73d216"), rgb("#cc0000"))       // Tango: sky blue, chameleon, scarlet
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
  swatch(black); [ SimplexAdapt (circles)] ; h(1.2em); swatch(black, dash: "dashed"); [ avro (squares)]; h(2em)
  for (i, c) in colors.enumerate() { box(width: 0.8em, height: 0.8em, fill: c); [ $d = #(i + 2)$]; h(1em) }
}))
