#set page(margin: (top: 20mm, bottom: 20mm, x: 17mm), header: context [
  #text(8pt, fill: rgb("#09655f"), weight: "bold")[MODEL REPORT]
  #h(1fr) #text(8pt, fill: rgb("#425968"))[#counter(page).display("1 / 1", both: true)]
  #v(-5pt)
  #line(length: 100%, stroke: .6pt + rgb("#adceca"))
])
#set text(size: 10pt, fill: rgb("#16334a"))
#set par(leading: 0.62em)
#set table(inset: 4pt, stroke: 0.35pt + rgb("#c9d7dd"),
  fill: (_, y) => if y == 0 { rgb("#deecef") } else if calc.odd(y) { rgb("#f5f8fa") })
#show table: set text(size: 8pt)
#show table.cell.where(y: 0): set text(weight: "bold")
#show figure.caption: set text(size: 9pt, fill: rgb("#425968"))
#show heading: set text(fill: rgb("#09655f"))
#show heading.where(level: 1): set block(above: 18pt, below: 10pt)
#show figure.where(kind: image): set block(breakable: false)
