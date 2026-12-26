# The complete guide to ancestral reconstruction

Can you recover a lost sequence when many surviving copies inherited the same mistake? These three files teach the project through one example. Four observed strings come from an eight-letter original. Follow the evidence for the second letter to see why the model can be confident and wrong.

The guide covers the synthetic four-letter experiments in [v1.0.0](https://github.com/DebasisX/bio-com-research/tree/v1.0.0). The examples use simulated data. They do not test a treatment or a way to prevent mutations in cells.

## Choose a starting point

| File | What it contains | How to use it |
| --- | --- | --- |
| [AncestryMaster.pdf](AncestryMaster.pdf) | A 105-page course with biological background, worked equations, implementation notes, experiments and oral defense practice. | Open the PDF and use the linked contents on pages 2–4. Start on page 5 for the story or page 73 for the worked example. |
| [AncestryMaster.html](AncestryMaster.html) | The same lessons with search, an expandable index of the 203 release files and three interactive exercises. | [Download the HTML file](https://raw.githubusercontent.com/DebasisX/bio-com-research/main/the%20complete%20guide/AncestryMaster.html), save it with the `.html` extension and open it in a browser with JavaScript enabled. GitHub shows the source. The lessons and controls work offline. External source links need internet access. |
| [TraceAncestry.py](TraceAncestry.py) | A runnable walkthrough that imports the repository's algorithms, prints the intermediate calculations, repairs a flipped storage bit and checks two archived simulation records. | Clone the full repository, build the small C++ library and run the script as shown below. Keep the PDF open to pages 74–79. |

## Run the walkthrough

Use Linux or Windows Subsystem for Linux (WSL) with Git, Python 3.12, the Python `venv` module and GNU `g++` with C++17 support. If you already have the repository, start at its root on a revision that includes this folder and skip the first two commands.

```bash
git clone https://github.com/DebasisX/bio-com-research.git
cd bio-com-research
python3.12 -m venv .venv
. .venv/bin/activate
python3 -m pip install -r requirements.txt
(cd ancestry_followup/baseline && sh build.sh)
python3 "the complete guide/TraceAncestry.py" .
```

The final `.` tells the script where to find the repository. Keep the quotes around the path because the folder name contains spaces. Page 96 shows the command for a separately downloaded script. The command above uses the copy in this folder. The original release tag predates the guide, so stay on `main` to use this layout.

If Python reports a missing `jc69.so`, run the build command again from the repository root. The walkthrough loads the library from [ancestry_followup/baseline](../ancestry_followup/baseline/), which has its own [build script](../ancestry_followup/baseline/build.sh).

## Check your understanding

1. **Watch the wrong letter.** The hidden sequence is `GACGGTCG`. The forced prediction is `GCCGGTCG`. At the second character, one fitted tree gives C about 98.99% confidence. Averaging 32 fits lowers that to about 88.79%.
2. **Try the HTML quota control.** On the lesson matching page 78, move from five answers to six. The sixth answer is the wrong C. With a 95% confidence threshold the script prints `G?CG??CG`. Each `?` marks a position the estimator skipped. Five answers were correct in this example.
3. **Check the last lines of the script.** Look for `restored True` after the bit repair and `Both archived stream-zero records match.` after the two comparisons with [held_streams.csv.gz](../adaptive/results/held_streams.csv.gz). These checks exercise the stored output and the simulation replay separately.

For the wider verification suite, run `./check.sh` from the repository root. Pages 95–100 explain how to regenerate the experiments. The [technical report](../REPORT.md) presents the formal claims and their limits.
