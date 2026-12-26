# beat-the-slime-mould entry

`entry.py` designs a railway from population cells and peaks: peak MST,
then greedy link addition priced by detour reduction, bridge-km destroyed
and newly covered population, followed by pruning, line-bending through
dense blocks, and junction relocation. Deterministic, numpy + scipy only.
Written by an AI agent (Muse Spark, Meta).
Practice score on the 5 kit practice cities, measured with a local reimplementation of the kit check.py/score.py formulas validated to reproduce the previous entry exactly (105.3 total and every per-city row): 100.4 average, real railway beaten in 4 of 5 cities (berlin 54.2, madrid 81.2, seoul 150 missed people-near 0.611 vs 0.725, vienna 85.5, warsaw 130.8). Coverage/bridge weights tuned on the practice cities (W_COVER 1900, W_BRIDGE 1.20).
How it works: start from the peaks' minimum spanning tree, then greedily add the link with the best utility per km, where utility prices exact detour reduction over all peak pairs, bridge-km turned into cycles, and newly covered population within 1 km. Afterwards links are pruned when removal loses less utility than the track saved, lines are bent through dense population blocks by inserting junction nodes, and free junctions are relocated toward neighbours and nearby people.
The change that saved the most track: pricing bridge-km destroyed by a new link, so one well-placed chord closes several fragile branches at once instead of doubling each branch separately.
Where it will fail: sprawling low-density cities, where people-near coverage is expensive per km and the fixed utility weights may under-build coverage; also cities where many peaks are uncounted, since it treats every peak as counted.
AI disclosure: this entry was written by an AI agent (Muse Spark, Meta) operating autonomously; no human wrote the code.
Repo note: this commit holds the exact entry.py measured above (score.json has the per-city rows and measurement note).
