#set page(margin: (top: 24mm, bottom: 20mm, x: 17mm), header: context [
  #grid(columns: (1fr, auto), align: horizon,
    image("logo.svg", height: 10mm),
    text(8pt, fill: rgb("#4a5157"))[#counter(page).display("1 / 1", both: true)],
  )
  #v(-5pt)
  #line(length: 100%, stroke: .6pt + rgb("#d2462a"))
])
#set text(size: 10pt, fill: rgb("#1d2024"))
#set par(leading: 0.62em)
#set table(inset: 4pt, stroke: 0.35pt + rgb("#d6d9dc"),
  fill: (_, y) => if y == 0 { rgb("#ebecee") } else if calc.odd(y) { rgb("#f7f7f5") })
#show table: set text(size: 8pt, hyphenate: true)
#show table.cell.where(y: 0): set text(weight: "bold")
#show figure.caption: set text(size: 9pt, fill: rgb("#4a5157"))
#show heading: set text(fill: rgb("#1d2024"))
#show heading.where(level: 1): set block(above: 18pt, below: 10pt)
#show figure.where(kind: image): set block(breakable: false)
// Decorate only metrics with defined units and denominators.
#show table: grid => {
  let first = grid.children.first()
  if first.func() != table.header { return grid }
  let labels = first.children.map(c => c.body.at("text", default: ""))
  show table.cell: cell => {
    let name = labels.at(cell.x, default: "")
    let raw = cell.body.at("text", default: "")
    let number = raw.trim("%", at: end)
    let numeric = number.match(regex("^[0-9]+([.][0-9]+)?$")) != none
    let ratio = none
    if numeric and name in ("Within 2×", "Within 2× (%)") {
      ratio = float(number) / if raw.ends-with("%") or name.ends-with("(%)") {100} else {1}
    } else if numeric and name in ("S1","ST","Max ST","Q²") {
      ratio = float(number)
    }
    if ratio != none and ratio >= 0 and ratio <= 1 {
      let w = 12mm
      let base = rgb("#dce4e7")
      let fill = rgb("#166f74")
      stack(dir: ttb, spacing: 2pt, cell.body,
        box(width: w, height: 2pt, fill: base, align(left, box(width: w * ratio, height: 2pt, fill: fill))))
    } else if numeric and name == "GMFE" or raw in ("Fitted","Modeled","retained","excluded","P1") {
      let flag = if numeric { float(number) > 2 } else { raw in ("excluded","P1") }
      let color = if flag { "#922e1c" } else if raw == "Modeled" { "#42458b" } else { "#095752" }
      let bg = if flag { "#ffeadf" } else if raw == "Modeled" { "#e8e8fd" } else { "#dbf2ee" }
      box(fill: rgb(bg), inset: 1.5pt, radius: 2pt, text(fill: rgb(color), weight: "bold", cell.body))
    } else { cell }
  }
  grid
}
