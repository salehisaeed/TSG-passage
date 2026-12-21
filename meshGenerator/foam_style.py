"""Rewrite the blockMeshDict of classy_blocks in the usual layout of the OpenFOAM tutorials."""
import re

HEADER = r"""/*--------------------------------*- C++ -*----------------------------------*\
| =========                 |                                                 |
| \\      /  F ield         | OpenFOAM: The Open Source CFD Toolbox           |
|  \\    /   O peration     | Version:  v2612                                 |
|   \\  /    A nd           | Website:  www.openfoam.com                      |
|    \\/     M anipulation  |                                                 |
\*---------------------------------------------------------------------------*/
FoamFile
{
    version     2.0;
    format      ascii;
    class       dictionary;
    object      blockMeshDict;
}
// * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * * //
"""
FOOTER = "// ************************************************************************* //"


def tidy(path):
    lines = [line.strip() for line in path.read_text().splitlines()]
    start = lines.index("geometry")  # after the header
    end = lines.index("mergePatchPairs")  # empty, and only the scale comes after it
    scale = next(line for line in lines if line.startswith("scale")).split()[1]

    out = [HEADER, f"scale   {scale}"]
    depth = 0
    for line in lines[start:end]:
        if not line:
            continue
        if line in ("}", "};", ")", ");"):
            depth -= 1
            line = line.replace("};", "}")
        elif depth == 0 and line not in ("{", "("):
            out.append("")  # blank line before each section
        elif out[-1].strip() == "}":
            out.append("")  # and between the patches
        out += ["    " * depth + part for part in split(line)]
        if line in ("{", "("):
            depth += 1

    path.write_text("\n".join(out) + "\n\n\n" + FOOTER + "\n")


def split(line):
    """One line of classy_blocks as one or more lines of the new file."""
    if line.startswith("("):
        return [line]  # vertex or face

    line = line.split("//")[0].strip()
    line = re.sub(r"\( (.*?) \)", r"(\1)", line)
    if line.startswith("hex"):
        block, kind, grading = re.match(r"(.*) (\w+Grading) \((.*)\)", line).groups()
        numbers = [f"{float(number):.6g}" for number in grading.split()]
        if kind == "edgeGrading" and all(len(set(numbers[i : i + 4])) == 1 for i in (0, 4, 8)):
            kind, numbers = "simpleGrading", numbers[::4]  # the same grading on all four edges
        if kind == "simpleGrading":
            return [block, f"{kind} ({' '.join(numbers)})"]
        directions = [" ".join(numbers[i : i + 4]) for i in (0, 4, 8)]
        return [block, kind, "(", *(f"    {direction}" for direction in directions), ")"]
    if line.startswith("spline"):
        name, points = line.split(" ((")
        points = points.removesuffix("))").split(") (")
        return [name, "(", *(f"    ({point})" for point in points), ")"]
    if line.endswith(";") and " " in line:
        keyword, value = line.split(" ", 1)
        return [f"{keyword:<15} {value}"]
    return [line]
