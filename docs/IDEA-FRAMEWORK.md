# How to generate an original research idea

A reusable procedure, assembled from the published evidence on where original ideas
actually come from, plus the eight stages of this project's own idea hunt — including the
three times it picked a direction that turned out to be already in print.

Written to be run again. Each stage has an action and a kill criterion.

---

## 0. A correction to the premise

There is no single "Cambridge framework" or "MIT framework" for having original ideas.
I looked. What exists is:

- **a scattered advice literature** by senior scientists (Hamming, Alon, Medawar),
- **a quantitative literature** in scientometrics that measures which papers turn out to
  matter and what they had in common,
- **a few genuine institutional processes** — Stanford Biodesign is real and teaches a
  defined method; DARPA's Heilmeier Catechism is a real screening instrument,
- and **a design-research literature** on analogy and distance.

Nobody has proved any of it causes good ideas. The advice literature is sampled on
survivors — it is Nobel laureates explaining their own success, which is the weakest form
of evidence there is. Hamming said so himself about his most famous claim: he saw "a
pretty good correlation" between scientists who worked with their office doors open and
those who did important work, and admitted he could not show cause and effect.

The quantitative literature is better evidence but measures **citations**, not truth or
usefulness. Treat all of this as a checklist that reduces obvious mistakes, not a recipe
that produces originality.

---

## 1. What the evidence actually says

Six findings, each with its source and its number.

### 1.1 Mostly conventional, with a strange minority — not maximum novelty

**Uzzi et al., *Science* 2013.** 17.9 million papers, five decades of Web of Science. The
highest-impact papers were **not** the most novel. They were built on a largely conventional
base of prior work with an unusual combination inserted into it. Teams were **37.7% more
likely** than solo authors to put a novel combination into otherwise familiar territory.

**The operational reading:** an original idea is roughly 90% things your field already
accepts, plus one element it would not have expected. An idea that is strange all the way
through does not land — it has nothing for the field to grip.

### 1.2 Distance from the field helps — this is your actual question

**Jeppesen & Lakhani, *Organization Science* 2010.** Nearly 200 InnoCentive challenges,
problems that in-house corporate scientists had failed to solve. The further a solver's
technical field was from the problem's field, the **more likely they were to win.** The
authors attribute it to a useful ignorance of the field's prevailing assumptions.

*(Secondary accounts give further figures — 30% of challenges solved by outsiders, women
23.4% more likely to win — which I did not verify against the paper.)*

### 1.3 But maximum distance is worse than moderate distance

The design-by-analogy literature consistently finds a trade: as analogical distance
increases, **novelty rises while quality and quantity fall.** Reviews report that a
*moderate* analogical distance gives the best overall ideation performance.

**The operational reading:** import from a neighbouring discipline, not from the furthest
one you can think of. Physics → biology works. Astrology → biology does not.

### 1.4 Tools cause more revolutions than ideas do

**Freeman Dyson.** In the last five centuries he counts roughly **twenty tool-driven
revolutions against about six concept-driven ones.** His distinction is sharp and worth
memorising: *a concept-driven revolution explains old things in new ways; a tool-driven
revolution discovers new things that then have to be explained.*

**The operational reading:** your instinct — bring a tool from another field to an old
problem — is the statistically dominant route to a revolution, by roughly three to one.

### 1.5 Choose on two axes, and distrust both

**Uri Alon, *Molecular Cell* 2009, "How To Choose a Good Scientific Problem."** Plot every
candidate project on **feasibility** (roughly, how long to finish) against **interest**
(how much is learned). If A beats B on both, delete B.

His warning is the useful part: *problems that look easy on paper are often hard in
reality, and problems that look hard on paper are nearly impossible.* And "interest" is not
objective — it depends on your own worldview, so the choice forces you to examine it.

### 1.6 "Important" means attackable, not prestigious

**Richard Hamming, Bell Labs, 1986, "You and Your Research."** His definition is stricter
than the usual one: a problem is important when **you have a reasonable line of attack on
it** — not because the field says it matters. Everyone knows the great unsolved problems;
almost nobody has a way in. The great unsolved problem with no attack is not an important
problem for you.

He also argues knowledge compounds — each thing learned enlarges what can be learned next —
which is an argument for staying in one area long enough to accumulate, rather than
switching fields for novelty.

---

## 2. The procedure

Eight stages. Each has an action and a kill criterion. Stages 4 and 5 are where almost all
the failures happen.

### Stage 1 — Stake a home field, and stay in it

You need the conventional 90% (§1.1) and the compounding (§1.6). Originality is not
field-hopping; it is standing in one place and reaching into another.

**Action:** name the field you are willing to spend years in.
**Kill:** if you cannot name it, nothing downstream will work.

### Stage 2 — Harvest needs, not ideas

**Stanford Biodesign.** Three phases — Identify, Invent, Implement — and the discipline is
that **Identify comes first and takes longest**. Teams collect hundreds of needs *without
judging them*, then filter hard. One published fellowship pattern: **200+ needs → top 16
written as formal specifications → final 3–4.**

A need statement describes the *change in outcome required*, never the solution. "A way to
know whether a designed protein's in-cell partners can be predicted" is a need. "Build a
crosstalk predictor" is a solution wearing a need's clothing.

**Action:** write 20–50 need statements before allowing yourself a single solution.
**Kill:** any statement containing a proposed method goes back for rewriting.

### Stage 3 — Find the field's stuck number

This is the stage the formal literature does not have, and it is the one that has worked
best in this project. A field's real blocker is usually **a specific small number that
everyone has quietly accepted.**

Examples found in this project's own research:

| field | the stuck number | what it blocks |
|---|---|---|
| protein circuits | **6** orthogonal parts usable in a cell | circuits that compute |
| conformational ensembles | **10** CASP targets; 298 ensemble models in SASBDB | models of protein motion |
| designed-binder specificity | **0** proteome-wide in-cell measurements | knowing what a design touches |

A stuck number converts a vague direction ("beyond binders") into a problem with an edge.

**Action:** for your candidate area, find the number and the reason nobody has raised it.
**Kill:** if there is no number, you have a topic, not a problem.

### Stage 4 — Import a tool at moderate distance

The core move (§1.2, §1.3, §1.4). Ask: **what instrument exists in a neighbouring field
that this field has not yet pointed at its stuck number?**

Prompts that generate candidates:

- Which other field routinely measures the quantity that is missing here?
- Which field already hit this exact wall, and what three things did it build to get past
  it? *(Gene-circuit engineering built characterised part libraries, a compiler, and
  context models. Protein circuits have none of the three. That comparison was the most
  productive single question asked in two months of this project.)*
- What became cheap in the last 24 months that was expensive before? Cheapness changes
  which problems are attackable, which by Hamming's definition (§1.6) changes which are
  important.
- What is this field verifying by hand that could be verified computationally?

**Action:** name the tool, the source field, and the exact quantity it would supply.
**Kill:** if the source field is more than one discipline away, expect quality to fall
(§1.3). Prefer the nearer import.

### Stage 5 — Check occupancy before you fall in love

**The stage this project learned the hard way, three times in two weeks.** Each time the
direction was sound; each time somebody closer to the data had already published it.

| what was "found" | who had already published it |
|---|---|
| structure scores do not predict function | the dataset's own authors, in their results section |
| composition predicts success, confounded by designer | same paper, with a better mechanism |
| combining confidence scores does not help | an independent group, weeks earlier |

The pattern behind all three: **every one started from a public dataset.** Dataset-first
thinking is a race you begin behind, because the people who made the data are already
running it.

**Action:** before any work, search five ways — the obvious phrasing, the mechanism, the
tool, the dataset's name, and the names of the three labs most likely to care. Read the
full text of anything close, not the abstract.
**Kill:** if the headline claim is already in someone's results section, stop. A
replication is worth recording and is not a project.

### Stage 6 — Apply the two filters

**Alon's plane (§1.5):** feasibility against interest; delete anything dominated on both.
**Hamming's test (§1.6):** do you have a reasonable line of attack? Not "is it important"
— everyone's list of important problems is the same. Yours is the one you can get into.

The two interact. An idea is yours when it sits at the intersection of what the field needs
(Stage 2), where the field is stuck (Stage 3), what you can newly bring (Stage 4), and what
you specifically can attack (this stage).

**Kill:** no line of attack means no project, however important the problem.

### Stage 7 — Run the Heilmeier Catechism

DARPA's screening instrument, used since the 1970s. **Officially eight questions** — the
"nine questions" versions in circulation split risks and payoffs into two.

1. What are you trying to do? **Articulate your objectives with absolutely no jargon.**
2. How is it done today, and what are the limits of current practice?
3. What is new in your approach and why do you think it will be successful?
4. Who cares? If you succeed, what difference will it make?
5. What are the risks and the payoffs?
6. How much will it cost?
7. How long will it take?
8. What are the mid-term and final "exams" to check for success?

Question 1 does most of the work. An idea that cannot be stated without jargon is usually
not yet an idea. Question 8 does the rest: if you cannot name the exam, you cannot fail,
and work that cannot fail is not research.

### Stage 8 — Name the cheapest decisive experiment

The last stage, and the one that protects everything above it. Before committing, identify
the single test that could **kill the idea in a day or two.** Then do that first.

This project's current example: *one designed protein screened against 10,000 human
proteins, at a 1% false-positive rate, yields 100 spurious hits.* If that is where the
arithmetic lands, the whole direction is noise — and the calculation takes an afternoon.

**Action:** write the kill test and its threshold before starting.
**Kill:** if no cheap test can distinguish your idea from a bad one, the idea is not yet
falsifiable.

---

## 3. The procedure in one line each

1. **Home field** — pick one, stay.
2. **Needs** — 20–50 of them, no solutions allowed.
3. **Stuck number** — find the number the field has accepted.
4. **Import** — a tool from one discipline away, aimed at that number.
5. **Occupancy** — five searches, full texts, before falling in love.
6. **Filters** — Alon's two axes, Hamming's line of attack.
7. **Heilmeier** — eight questions, no jargon in the first.
8. **Kill test** — the cheapest thing that could prove you wrong. Do it first.

---

## 4. Honest limits of this document

- **The advice literature is survivorship-biased.** Hamming and Alon are describing what
  worked for them. Nobody ran the control group.
- **The quantitative literature measures citations**, not correctness or usefulness. Uzzi's
  finding is about what gets cited.
- **I did not verify a Cambridge or MIT framework exists.** The premise that these
  institutions teach a named method for idea generation was not confirmed; Stanford
  Biodesign is the one genuine institutional process I found, and it is specific to medical
  devices.
- **Several numbers come from secondary sources**, flagged where used: the InnoCentive 30%
  and 23.4% figures, and the Biodesign 200/16/3–4 funnel.
- **Stages 3 and 5 are not from the literature.** They are this project's own, derived from
  what worked and what failed over eight research passes. They have no evidence behind them
  beyond that.
- **No framework generates ideas.** Every stage here is a filter. Filters remove bad ideas;
  they do not produce good ones. The generating step is Stage 4, and it still depends on
  knowing two fields well enough to see the correspondence.

---

## Sources

- Uzzi, Mukherjee, Stringer, Jones. *Atypical Combinations and Scientific Impact.* Science
  342:468–472, 2013.
- Jeppesen & Lakhani. *Marginality and Problem-Solving Effectiveness in Broadcast Search.*
  Organization Science, 2010.
- Dyson, F. On tool-driven versus concept-driven revolutions.
- Alon, U. *How To Choose a Good Scientific Problem.* Molecular Cell 35:726–728, 2009.
- Hamming, R. *You and Your Research.* Bell Communications Research, 7 March 1986.
- Stanford Byers Center for Biodesign — the Identify / Invent / Implement process.
- DARPA — the Heilmeier Catechism.
- Stokes, D. *Pasteur's Quadrant* — use-inspired basic research, for the separate question
  of whether to aim at use or understanding.
- Design-by-analogy reviews on analogical distance and ideation quality.
