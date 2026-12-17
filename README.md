# labeled-potential-cycles

Exact rational inference for color values in a bipartite table with missing
observations. Each observed cell says its color value is the sum of a row and
a column potential. Colors may repeat. Given a linear equality in the color
values, decide if it follows, or return a complete exact counterexample.

    >>> from labeled_potential_cycles import PotentialSpace
    >>> p = PotentialSpace([(0,0,0),(0,1,1),(1,0,2),(1,1,3)])
    >>> p.rank
    1
    >>> p.implies({0:1,1:-1,2:-1,3:1})
    True
    >>> w = p.counterexample({0:1})
    >>> w.colors[0] != 0
    True
    >>> w.rows[1] + w.columns[1] == w.colors[3]
    True

For each connected component, a spanning tree determines every potential
relative to its root as a sparse linear form in the color values. Substituting
into the remaining edges gives fundamental-cycle constraints. Exact Gaussian
elimination in the color coordinates checks a query. If it is not implied,
assigning one free color and back-substituting gives a violating color vector
and actual row/column potentials. No floating point or numerical tolerance.
Row and column identifiers are separate nonnegative integer namespaces.
Rank counts color restrictions, not the number of observed edges.

Pure Python 3.10+; designed for bounded color spaces. Exact fractions can grow
with input, and worst-case sparse forms can become dense. Run the test suite
with `python -B -m unittest` and examples with
`python -B -m doctest README.md`. MIT licensed.
