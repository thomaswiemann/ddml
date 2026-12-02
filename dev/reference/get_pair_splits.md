# Construct Leave-Two-Out Inner Cross-Validation Splits

Given \\K \ge 3\\ outer cross-fitting folds \\\\I_k\\\_{k=1}^{K}\\
partitioning \\I = \\1, \ldots, n\\\\, constructs inner validation folds
for each outer training set \\I_k^c = I \setminus I_k\\ by reusing the
remaining \\K - 1\\ outer folds, together with the \\\binom{K}{2}\\
unordered fold pairs for symmetric training reuse.

## Usage

``` r
get_pair_splits(subsamples)
```

## Arguments

- subsamples:

  List of at least 3 outer fold index vectors partitioning \\\\1,
  \ldots, n\\\\.

## Value

A list with components:

- `cv_subsamples`:

  List of length \\K\\; element `k` is a list of \\K - 1\\ integer
  vectors giving the positions of each remaining outer fold inside
  `setdiff(1:n, subsamples[[k]])`.

- `pairs`:

  List of length \\\binom{K}{2}\\ over unordered pairs \\1 \le k_1 \<
  k_2 \le K\\, each containing `k1`, `k2`, `train_idx`, `test_k1`,
  `test_k2`, `pos_k2_in_train_k1`, and `pos_k1_in_train_k2`.
