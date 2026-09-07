#import "@preview/ctheorems:1.1.3": *

#let theorem = thmbox("theorem", "Theorem", fill: rgb("#eeffee"), base_level: 1)
#let corollary = thmplain(
  "corollary",
  "Corollary",
  base: "theorem",
  titlefmt: strong,
)
#let definition = thmbox(
  "definition",
  "Definition",
  inset: (x: 1.2em, top: 1em),
  base_level: 1,
)
#let example = thmplain("example", "Example", base_level: 1)
#let proof = thmproof("proof", "Proof")
#let remark = thmplain("remark", "Remark", base_level: 1)
#let proposition = thmplain("proposition", "Proposition", base_level: 1)
#let lemma = thmplain("lemma", "Lemma", base_level: 1)
