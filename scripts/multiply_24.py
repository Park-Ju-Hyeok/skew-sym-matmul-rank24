#!/usr/bin/env python3
"""Minimal usage example: multiply a skew-symmetric by a symmetric 4x4 matrix with 24 products."""
import sys
from fractions import Fraction as F
sys.path.insert(0, str(__import__("pathlib").Path(__file__).resolve().parents[1] / "verification" / "code"))
from common import load_rational, skew_matrix, sym_matrix, matmul
from verify_rational import multiply_24

data = load_rational()
x = [F(1), F(2), F(-3), F(0), F(5), F(1, 2)]     # skew coordinates (6)
y = [F(i + 1) for i in range(10)]                # symmetric coordinates (10)
C = multiply_24(x, y, data)
ref = matmul(skew_matrix(x), sym_matrix(y))
print("C (24 products):", [str(v) for v in C])
print("equals A@B:", C == [ref[i][j] for i in range(4) for j in range(4)])
