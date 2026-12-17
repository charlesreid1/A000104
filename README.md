# A000104: Free Polyominoes Without Holes

Programs for counting free polyominoes without holes ([A000104](http://oeis.org/A000104)).

Python program in `python/` directory

Rust program in `rust/` directory

Checks on the run outputs in `checks.py`

Algorithm descriptions and writeups in `tex/` directory: `a000104.tex`, "New A000104 terms: algorithms and program" (terms to n = 46), and `a000104-v2.tex`, "New A000104 terms to n = 50: split runs and symmetry-group searches"

Expanded b-files, Jensen's series, and the run outputs in the `data/` directory: `b000104.txt`, `b001419.txt`, `b006724.txt`, `b056879.txt` and `b056881.txt` to `b056884.txt` are this program's b-files to n = 50; `bfile-hole-free-axis-through-cells.txt` and `bfile-hole-free-axis-between-cells.txt` split A056879 by whether the one mirror line runs through a row of cells or between two rows, to 50 cells; `components-50.txt`, `groups-50.txt` and `terms-50.txt` are the counts and terms to n = 50, and `parts-50.txt` and `groups-centers-50.txt` are the counts by axis position and by center behind the A056879 split; `b*.original.txt` are the OEIS b-files, kept for the checks, and `b006724.original.ERROR.txt` is the OEIS A006724 b-file, whose F(42) is wrong
