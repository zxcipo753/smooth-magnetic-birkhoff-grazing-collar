"""Check the structure of the LaTeX manuscript. No mathematical claims are tested."""
import argparse
from hashlib import sha256
from pathlib import Path
import re
import subprocess
import tempfile

SOURCE = Path(__file__).resolve().parent.parent / "main.tex"
EQUATIONS = (0, 1, 6, 2, 8, 10, 7, 3, 3, 9, 14, 3, 10, 1, 5, 0)


def check_document(tex):
    # Remove comments, leaving the contents of the document environment.
    body = re.sub(r"(?<!\\)%[^\n]*", "", tex)
    assert body.count(r"\begin{document}") == body.count(r"\end{document}") == 1
    body = body.split(r"\begin{document}")[1].split(r"\end{document}")[0]
    stack = []
    for m in re.finditer(r"\\(begin|end)\{([^{}]+)\}", body):
        action, name = m.groups()
        if action == "begin":
            stack.append(name)
        else:
            assert stack and stack.pop() == name, m.group()
    assert not stack, stack
    level = 0
    for char in re.sub(r"\\[{}]", "", body):
        level += (char == "{") - (char == "}")
        assert level >= 0, "Unmatched closing brace"
    assert level == 0, "Unbalanced braces"
    assert "$" not in re.sub(r"\$[^$\n]+\$", "", body), "Unbalanced inline mathematics"
    displays = re.findall(r"(?ms)^\\\[\s*$.*?^\\\]\s*$", body)
    assert len(displays) == len(re.findall(r"(?m)^\\\[$", body)) == 156
    assert len(re.findall(r"(?m)^\\\]$", body)) == len(displays)

    sections = re.split(r"(?m)^\\section\{", body)[1:]
    assert len(sections) == len(EQUATIONS), "Expected 16 numbered sections"
    for k, (part, count) in enumerate(zip(sections, EQUATIONS), 1):
        assert part.splitlines()[0].endswith(r"\label{sec:%d}" % k), k
        subs = re.findall(r"\\subsection\{[^{}]+\}\\label\{sec:([\d.]+)\}", part)
        assert len(subs) == part.count(r"\subsection{"), k
        assert subs == ["%d.%d" % (k, j + 1) for j in range(len(subs))], subs
        nums = re.findall(r"\\begin\{equation\}\\label\{eq:([\d.]+)\}", part)
        assert len(nums) == part.count(r"\begin{equation}"), k
        assert nums == ["%d.%d" % (k, j + 1) for j in range(count)], (k, nums)

    labels = re.findall(r"\\label\{([^}]+)\}", body)
    assert len(labels) == len(set(labels)), "Duplicate label"
    refs = set(re.findall(r"\\(?:eq)?ref\{([^}]+)\}", body))
    assert not refs.difference(labels), refs.difference(labels)
    bib = re.findall(r"\\bibitem(?:\[[^]]+\])?\{([^}]+)\}", body)
    assert len(bib) == 18, "Expected 18 bibliography entries"
    assert len(bib) == len(set(bib)), "Duplicate citation key"
    cited = {key.strip() for group in re.findall(r"\\cite(?:\[[^]]+\])?\{([^}]+)\}", body)
             for key in group.split(",")}
    assert cited == set(bib), cited.symmetric_difference(bib)
    print("%d sections, %d numbered and %d unnumbered displays, %d cited references"
          % (len(sections), sum(EQUATIONS), len(displays), len(bib)))


def typeset(tex):
    # Keep build products out of the repository and use only cached resources.
    with tempfile.TemporaryDirectory() as folder:
        work = Path(folder)
        (work / SOURCE.name).write_text(tex, encoding="utf-8")
        result = subprocess.run(["tectonic", "-C", "--untrusted", "--keep-logs", SOURCE.name],
                                cwd=work, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                text=True)
        if result.returncode or re.search(r"(?im)^(warning|error):", result.stdout):
            raise RuntimeError(result.stdout)
        log = (work / "main.log").read_text(encoding="utf-8", errors="replace")
        issues = [line for line in log.splitlines()
                  if re.search(r"Warning:|Missing character:|(?:Over|Under)full \\[hv]box", line)]
        assert not issues, issues
        assert (work / "main.pdf").read_bytes().startswith(b"%PDF-")
        print("Cached Tectonic build passed without warnings")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tex", action="store_true", help="also compile the full manuscript offline")
    args = parser.parse_args()
    text = SOURCE.read_text(encoding="utf-8")
    check_document(text)
    if args.tex:
        typeset(text)
    print("main.tex SHA-256", sha256(SOURCE.read_bytes()).hexdigest())
