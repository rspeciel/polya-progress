#!/usr/bin/env python3
"""Assemble a necessary-condition relaxation for the planar Polya problem.

This program DOES NOT optimize, invoke a solver, or certify the target 775/768.
Success of this finite relaxation at that target is unknown.  It assembles an
exact rational SDP whose operator model is realized by suitably localized
planar Dirichlet domains.  The localization implication is external to this
file.  Its normalized coordinate scale is L=65536 and eta=2/L=1/32768.

The two functionals are phi(W)=Tr(P W)/C and psi(W)=Tr(B W)/C, where
R=(H+1)^(-1), T=R^(1/2)(D_x+i D_y)R^(1/2), B=R-T T*, C=area/(4*pi),
and P=1_{R>=1/2}.  The coordinate operator m=M/L has norm <=1/sqrt(2);
n=m*+eta T* satisfies the same norm bound.  Reflection averaging permits
real word moments, but adjoints are NOT identified with the original letters.
Only a word and its reverse-star word share a moment variable.
The scalar cuts psi(R^k)<=1/(k+1), k=1,2,3,4, follow from the shifted
trace identity and the Fourier--Berezin bound; see companion shift_cut.tex.

All coefficients use fractions.Fraction.  There are no numerical or solver
dependencies.  Default invocation assembles and audits the model, then prints
counts.  --output PATH additionally writes sparse rational JSON.  The JSON
stores only the upper triangle of each real symmetric PSD matrix.
--analyze-equalities performs exact sparse Gaussian elimination as an
assembly diagnostic.  --reduce-equalities additionally substitutes its
affine free-variable parameterization into every PSD entry and the objective.
Neither operation is optimization.  --summary-output PATH saves the counts.
--rotation-invariant additionally averages rotations, sets every nonzero-charge
word moment to zero, and splits PSD matrices along their exact zero off-blocks.
This optional symmetry reduction preserves the objective and all constraints.
--compress-common-kernels, together with --reduce-equalities, selects exact
independent affine coefficient-columns in each PSD block.  It exports rational
K with A(x)=K^T A(x)[I,I] K and verifies every affine coefficient.  This is an
equivalent cone compression, not an optimization or a strict-feasibility test.

Explicit omissions: the optional 78-column exact-derivative augmentation;
all higher-degree constraints; further shift constraints; compactness and bare trace
moments of T^k; and any claim that the present constraints prove 0.99.
"""

from __future__ import annotations

import argparse
from collections import Counter
from dataclasses import dataclass
from fractions import Fraction
from itertools import product
import json
from pathlib import Path
import sys
from time import perf_counter
from typing import Callable, Dict, Iterable, List, Sequence, Tuple


Q = Fraction
Word = Tuple[int, ...]
Polynomial = Dict[Word, Fraction]
SYMBOLS = ("m", "m_star", "T", "T_star", "R", "P")
STAR = (1, 0, 3, 2, 4, 5)
CHARGES = (1, -1, 1, -1, 0, 0)
ETA = Q(1, 32768)
COORDINATE_SCALE = 65536
MAX_DEGREE = 4
TARGET = Q(775, 768)
EMPTY: Word = ()


def word_star(word: Word) -> Word:
    return tuple(STAR[letter] for letter in reversed(word))


def canonical_word(word: Word) -> Word:
    return min(word, word_star(word))


def word_charge(word: Word) -> int:
    return sum(CHARGES[letter] for letter in word)


def words_upto(degree: int) -> List[Word]:
    return [word for size in range(degree + 1)
            for word in product(range(len(SYMBOLS)), repeat=size)]


def p_clean(poly: Polynomial) -> Polynomial:
    return {word: Q(value) for word, value in poly.items() if value}


def p_word(word: Word) -> Polynomial:
    return {word: Q(1)}


def p_constant(value: Fraction | int) -> Polynomial:
    return {EMPTY: Q(value)} if value else {}


def p_add(*polys: Polynomial) -> Polynomial:
    result: Polynomial = {}
    for poly in polys:
        for word, value in poly.items():
            result[word] = result.get(word, Q(0)) + value
    return p_clean(result)


def p_scale(poly: Polynomial, value: Fraction | int) -> Polynomial:
    return p_clean({word: Q(value) * coefficient
                    for word, coefficient in poly.items()})


def p_sub(left: Polynomial, right: Polynomial) -> Polynomial:
    return p_add(left, p_scale(right, -1))


def p_mul(*polys: Polynomial) -> Polynomial:
    result = p_constant(1)
    for poly in polys:
        next_result: Polynomial = {}
        for left_word, left_value in result.items():
            for right_word, right_value in poly.items():
                word = left_word + right_word
                next_result[word] = (next_result.get(word, Q(0))
                                     + left_value * right_value)
        result = p_clean(next_result)
    return result


def p_star(poly: Polynomial) -> Polynomial:
    # All coefficients are real.  Reverse the letters and apply their stars.
    return p_clean({word_star(word): value for word, value in poly.items()})


def p_power(poly: Polynomial, exponent: int) -> Polynomial:
    return p_mul(*(poly for _ in range(exponent)))


def p_commutator(left: Polynomial, right: Polynomial) -> Polynomial:
    return p_sub(p_mul(left, right), p_mul(right, left))


def p_degree(poly: Polynomial) -> int:
    return max((len(word) for word in poly), default=0)


I = p_constant(1)
M, MS, T, TS, R, P = (p_word((index,)) for index in range(6))
N = p_add(MS, p_scale(TS, ETA))
NS = p_star(N)
B = p_sub(R, p_mul(T, TS))
BP = p_sub(R, p_mul(TS, T))
SIGMA_IMAGES = (N, NS, p_scale(TS, -1), p_scale(T, -1), R, P)


def p_sigma(poly: Polynomial) -> Polynomial:
    result: Polynomial = {}
    for word, coefficient in poly.items():
        term = p_mul(*(SIGMA_IMAGES[letter] for letter in word))
        result = p_add(result, p_scale(term, coefficient))
    return result


@dataclass
class Affine:
    terms: Dict[int, Fraction]
    constant: Fraction = Q(0)

    def cleaned(self) -> "Affine":
        return Affine({key: Q(value) for key, value in self.terms.items()
                       if value}, Q(self.constant))

    def is_zero(self) -> bool:
        return not self.constant and not any(self.terms.values())

    def plus(self, other: "Affine") -> "Affine":
        terms = dict(self.terms)
        for key, value in other.terms.items():
            terms[key] = terms.get(key, Q(0)) + value
        return Affine(terms, self.constant + other.constant).cleaned()

    def scaled(self, value: Fraction | int) -> "Affine":
        value = Q(value)
        return Affine({key: value * coefficient
                       for key, coefficient in self.terms.items()},
                      value * self.constant).cleaned()

    def minus(self, other: "Affine") -> "Affine":
        return self.plus(other.scaled(-1))

    def key(self) -> tuple:
        return (self.constant.numerator, self.constant.denominator,
                tuple((key, value.numerator, value.denominator)
                      for key, value in sorted(self.terms.items()) if value))

    def normalized_equality(self) -> "Affine":
        cleaned = self.cleaned()
        if not cleaned.terms:
            if cleaned.constant:
                raise ValueError("A generated equality is a nonzero constant")
            return cleaned
        pivot = cleaned.terms[min(cleaned.terms)]
        return cleaned.scaled(1 / pivot)

    def json(self) -> dict:
        return {
            "constant": [self.constant.numerator, self.constant.denominator],
            "terms": [[key, value.numerator, value.denominator]
                      for key, value in sorted(self.terms.items()) if value],
        }


class Assembler:
    def __init__(self, rotation_invariant: bool = False) -> None:
        self.rotation_invariant = rotation_invariant
        all_words = words_upto(MAX_DEGREE)
        if rotation_invariant:
            all_words = [word for word in all_words if word_charge(word) == 0]
        self.words = sorted({canonical_word(word) for word in all_words},
                            key=lambda word: (len(word), word))
        self.word_ids = {word: index for index, word in enumerate(self.words)}
        self.w1 = words_upto(1)
        self.w2 = words_upto(2)
        self.equalities: List[dict] = []
        self.eq_keys: set = set()
        self.psd_blocks: List[dict] = []
        self.eq_stats: Counter = Counter()
        self.block_stats: Counter = Counter()
        self.max_degree_used = 0

    def variable_id(self, functional: str, word: Word) -> int:
        if functional not in ("phi", "psi"):
            raise ValueError(f"Unknown functional: {functional}")
        if len(word) > MAX_DEGREE:
            raise ValueError(f"Moment above degree {MAX_DEGREE}: {word}")
        self.max_degree_used = max(self.max_degree_used, len(word))
        offset = 0 if functional == "phi" else len(self.words)
        return offset + self.word_ids[canonical_word(word)]

    def moment(self, functional: str, poly: Polynomial) -> Affine:
        terms: Dict[int, Fraction] = {}
        for word, value in poly.items():
            if self.rotation_invariant and word_charge(word) != 0:
                continue
            variable = self.variable_id(functional, word)
            terms[variable] = terms.get(variable, Q(0)) + value
        return Affine(terms).cleaned()

    def add_equality(self, name: str, expression: Affine) -> None:
        family = name.split("/", 1)[0]
        self.eq_stats[f"attempted:{family}"] += 1
        expression = expression.normalized_equality()
        if expression.is_zero():
            self.eq_stats["discarded_zero"] += 1
            return
        key = expression.key()
        if key in self.eq_keys:
            self.eq_stats["discarded_duplicate"] += 1
            return
        self.eq_keys.add(key)
        self.equalities.append({"name": name, **expression.json()})
        self.eq_stats[f"retained:{family}"] += 1

    def add_block(self, name: str, labels: Sequence,
                  entry: Callable[[object, object], Affine]) -> None:
        entries: List[dict] = []
        for row, left in enumerate(labels):
            for col in range(row, len(labels)):
                right = labels[col]
                value = entry(left, right).cleaned()
                if row != col:
                    reverse = entry(right, left).cleaned()
                    difference = value.minus(reverse)
                    if not difference.is_zero():
                        # Weighted trace formulas can need cyclicity before
                        # their symmetry is apparent.  Retain that equality.
                        self.add_equality(
                            f"matrix_symmetry/{name}/{row}/{col}", difference)
                        value = value.plus(reverse).scaled(Q(1, 2))
                if not value.is_zero():
                    entries.append({"row": row, "col": col, **value.json()})
        if not entries:
            self.block_stats["discarded_zero"] += 1
            return
        if not self.rotation_invariant:
            self.psd_blocks.append({"name": name, "size": len(labels),
                                    "upper_triangle": entries})
            self.block_stats[f"size:{len(labels)}"] += 1
            return
        # Exact graph splitting: disconnected index sets have identically zero
        # off-block affine entries, so their PSD constraints are independent.
        parent = list(range(len(labels)))

        def root(index: int) -> int:
            while parent[index] != index:
                parent[index] = parent[parent[index]]
                index = parent[index]
            return index

        for entry_value in entries:
            left, right = entry_value["row"], entry_value["col"]
            left_root, right_root = root(left), root(right)
            if left_root != right_root:
                parent[right_root] = left_root
        components: Dict[int, List[int]] = {}
        for index in range(len(labels)):
            components.setdefault(root(index), []).append(index)
        for component_number, indices in enumerate(sorted(components.values())):
            reindex = {old: new for new, old in enumerate(indices)}
            component_entries = [
                {**entry_value, "row": reindex[entry_value["row"]],
                 "col": reindex[entry_value["col"]]}
                for entry_value in entries if entry_value["row"] in reindex
            ]
            if not component_entries:
                self.block_stats["discarded_zero_component"] += 1
                continue
            self.psd_blocks.append({
                "name": f"{name}/component_{component_number}",
                "size": len(indices),
                "original_indices": indices,
                "upper_triangle": component_entries,
            })
            self.block_stats[f"size:{len(indices)}"] += 1

    def add_scalar_psd(self, name: str, expression: Affine) -> None:
        self.add_block(name, [0], lambda _left, _right: expression)

    def pairs(self, total_degree: int) -> Iterable[Tuple[Word, Word]]:
        by_degree = {degree: [word for word in self.w2
                              if len(word) == degree]
                     for degree in range(3)}
        # Trace support/corner identities also use words of length three.
        if total_degree >= 3:
            by_degree[3] = list(product(range(6), repeat=3))
        for left_degree in range(total_degree + 1):
            for right_degree in range(total_degree - left_degree + 1):
                for left in by_degree[left_degree]:
                    for right in by_degree[right_degree]:
                        yield left, right

    def assemble(self) -> None:
        self.audit_symbolic_conventions()
        self.add_normalization_and_trace_relations()
        self.add_operator_relations()
        for functional in ("phi", "psi"):
            self.add_moment_and_localizer_blocks(functional)
            self.add_subnormality_blocks(functional)
            self.add_word_norm_guards(functional)
        self.add_mixed_trace_gram()
        self.add_scalar_psd(
            "mass_bound/phi_le_three_halves",
            Affine({}, Q(3, 2)).minus(self.moment("phi", I)))
        for exponent in range(1, MAX_DEGREE + 1):
            self.add_scalar_psd(
                f"shift_trace_cut/psi_R_power_{exponent}",
                Affine({}, Q(1, exponent + 1)).minus(
                    self.moment("psi", p_power(R, exponent))))
        if self.max_degree_used != MAX_DEGREE:
            raise AssertionError("Unexpected maximum moment degree")

    def audit_symbolic_conventions(self) -> None:
        assert len(self.w1) == 7 and len(self.w2) == 43
        assert len(self.words) == (216 if self.rotation_invariant else 806)
        assert ETA * COORDINATE_SCALE == 2
        assert p_star(B) == B and p_star(BP) == BP
        assert p_sigma(B) == BP and p_sigma(BP) == B
        for index in range(6):
            generator = p_word((index,))
            assert p_sigma(p_sigma(generator)) == generator
            assert p_sigma(p_star(generator)) == p_star(p_sigma(generator))
        for word in self.words:
            assert word_star(word_star(word)) == word

    def add_normalization_and_trace_relations(self) -> None:
        self.add_equality("normalization/psi_one", self.moment("psi", I)
                          .minus(Affine({}, Q(1))))
        for index, word in enumerate(words_upto(3)):
            word_poly = p_word(word)
            value = self.moment("phi", word_poly)
            self.add_equality(f"phi_support/left/{index}",
                              self.moment("phi", p_mul(P, word_poly))
                              .minus(value))
            self.add_equality(f"phi_support/right/{index}",
                              self.moment("phi", p_mul(word_poly, P))
                              .minus(value))
        for index, (left, right) in enumerate(self.pairs(3)):
            x, y = p_word(left), p_word(right)
            self.add_equality(f"phi_corner_cyclicity/{index}",
                              self.moment("phi", p_mul(x, P, y))
                              .minus(self.moment("phi", p_mul(y, P, x))))
        for index, (left, right) in enumerate(self.pairs(2)):
            x, y = p_word(left), p_word(right)
            yp_x = p_mul(y, P, x)
            self.add_equality(f"psi_defect_cyclicity/{index}",
                              self.moment("psi", p_mul(x, B, y))
                              .minus(self.moment("psi", p_mul(y, B, x))))
            self.add_equality(f"defect_bridge/{index}",
                              self.moment("phi", p_mul(x, B, y))
                              .minus(self.moment("psi", yp_x)))
            # psi_B'(W)=psi_B(sigma(W)) after reflection averaging.
            self.add_equality(f"conjugate_defect_bridge/{index}",
                              self.moment("phi", p_mul(x, BP, y))
                              .minus(self.moment("psi", p_sigma(yp_x))))
        for index, word in enumerate(self.words):
            poly = p_word(word)
            self.add_equality(f"phi_reflection/{index}",
                              self.moment("phi", p_sigma(poly))
                              .minus(self.moment("phi", poly)))

    def add_operator_relations(self) -> None:
        relations = {
            "projection": p_sub(p_mul(P, P), P),
            "spectral_commutation": p_commutator(P, R),
            "coordinate_commutation": p_commutator(M, N),
            "defect_commutator": p_sub(p_commutator(MS, M),
                                        p_scale(B, ETA * ETA)),
            "resolvent_ward": p_add(p_commutator(M, R),
                                     p_scale(p_mul(T, R), ETA)),
            "conjugate_resolvent_ward": p_sub(p_commutator(N, R),
                                               p_scale(p_mul(TS, R), ETA)),
            "holomorphic_transport": p_sub(p_commutator(T, M),
                                             p_scale(p_mul(T, T), ETA)),
            "mixed_coordinate_derivative": p_sub(p_commutator(M, TS),
                                                   p_scale(B, ETA)),
        }
        for functional in ("phi", "psi"):
            for relation_name, relation in relations.items():
                for index, (left, right) in enumerate(
                        self.pairs(MAX_DEGREE - p_degree(relation))):
                    sandwiched = p_mul(p_word(word_star(left)), relation,
                                       p_word(right))
                    self.add_equality(
                        f"operator_relation/{functional}/{relation_name}/{index}",
                        self.moment(functional, sandwiched))

    def add_moment_and_localizer_blocks(self, functional: str) -> None:
        self.add_block(
            f"moment/{functional}", self.w2,
            lambda left, right: self.moment(
                functional, p_word(word_star(left) + right)))
        pr_symmetric = p_scale(p_add(p_mul(P, R), p_mul(R, P)), Q(1, 2))
        localizers = {
            "R_positive": R,
            "R_upper": p_sub(I, R),
            "P_positive": P,
            "P_upper": p_sub(I, P),
            "B_positive": B,
            "Bprime_positive": BP,
            "B_upper": p_sub(I, B),
            "Bprime_upper": p_sub(I, BP),
            "T_right_norm": p_sub(p_constant(Q(1, 4)), p_mul(TS, T)),
            "T_left_norm": p_sub(p_constant(Q(1, 4)), p_mul(T, TS)),
            "m_right_norm": p_sub(p_constant(Q(1, 2)), p_mul(MS, M)),
            "m_left_norm": p_sub(p_constant(Q(1, 2)), p_mul(M, MS)),
            "n_right_norm": p_sub(p_constant(Q(1, 2)), p_mul(NS, N)),
            "n_left_norm": p_sub(p_constant(Q(1, 2)), p_mul(N, NS)),
            "counting_lower": p_sub(pr_symmetric, p_scale(P, Q(1, 2))),
            "counting_upper": p_add(p_scale(p_sub(I, P), Q(1, 2)),
                                      p_scale(R, -1), pr_symmetric),
        }
        for name, localizer in localizers.items():
            assert p_star(localizer) == localizer
            self.add_block(
                f"localizer/{functional}/{name}", self.w1,
                lambda left, right, g=localizer: self.moment(
                    functional, p_mul(p_word(word_star(left)), g,
                                      p_word(right))))
        flat_blocks = {
            "plus": ((R, T), (TS, p_sub(I, R))),
            "minus": ((R, TS), (T, p_sub(I, R))),
        }
        labels = [(index, word) for index in range(2) for word in self.w1]
        for name, block in flat_blocks.items():
            self.add_block(
                f"derivative_block/{functional}/{name}", labels,
                lambda left, right, g=block: self.moment(
                    functional, p_mul(p_word(word_star(left[1])),
                                      g[left[0]][right[0]],
                                      p_word(right[1]))))

    def add_subnormality_blocks(self, functional: str) -> None:
        labels = [(index, word) for index in range(3)
                  for word in words_upto(2 - index)]
        assert len(labels) == 51
        for name, operator in (("m", M), ("n", N)):
            powers = [p_power(operator, index) for index in range(3)]
            starred_powers = [p_star(power) for power in powers]
            self.add_block(
                f"subnormality/{functional}/{name}", labels,
                lambda left, right, a=powers, ast=starred_powers:
                    self.moment(functional, p_mul(
                        p_word(word_star(left[1])), ast[right[0]],
                        a[left[0]], p_word(right[1]))))

    def add_word_norm_guards(self, functional: str) -> None:
        squared_norms = (Q(1, 2), Q(1, 2), Q(1, 4), Q(1, 4), Q(1), Q(1))
        mass = self.moment(functional, I)
        for index, word in enumerate(self.w2):
            cap = Q(1)
            for letter in word:
                cap *= squared_norms[letter]
            expression = mass.scaled(cap).minus(self.moment(
                functional, p_word(word_star(word) + word)))
            self.add_scalar_psd(f"word_norm/{functional}/{index}", expression)

    def add_mixed_trace_gram(self) -> None:
        labels = [(anchor, word) for anchor in ("P", "B") for word in self.w1]

        def entry(left: tuple, right: tuple) -> Affine:
            left_anchor, left_word = left
            right_anchor, right_word = right
            core = p_word(word_star(left_word) + right_word)
            if left_anchor == "P" and right_anchor == "P":
                return self.moment("phi", core)
            if left_anchor == "P" and right_anchor == "B":
                return self.moment("phi", p_mul(core, B))
            if left_anchor == "B" and right_anchor == "P":
                # Tr(B u* v P)=Tr(P B u* v).
                return self.moment("phi", p_mul(B, core))
            # Tr(B u* v B)/C=psi(u* v B).
            return self.moment("psi", p_mul(core, B))

        self.add_block("mixed_trace_gram", labels, entry)

    def summary(self) -> dict:
        block_sizes = Counter(block["size"] for block in self.psd_blocks)
        equality_nonzeros = sum(len(row["terms"]) for row in self.equalities)
        psd_entries = sum(len(block["upper_triangle"]) for block in self.psd_blocks)
        psd_nonzeros = sum(len(entry["terms"]) for block in self.psd_blocks
                          for entry in block["upper_triangle"])
        return {
            "kind": "necessary-condition relaxation; no optimization",
            "target": [TARGET.numerator, TARGET.denominator],
            "target_status": "unknown",
            "operator_letters": len(SYMBOLS),
            "rotation_invariant": self.rotation_invariant,
            "maximum_word_degree": self.max_degree_used,
            "common_canonical_words": len(self.words),
            "real_moment_variables": 2 * len(self.words),
            "equalities_after_exact_deduplication": len(self.equalities),
            "equality_nonzero_coefficients": equality_nonzeros,
            "psd_blocks": len(self.psd_blocks),
            "psd_block_size_histogram": {str(size): block_sizes[size]
                                          for size in sorted(block_sizes)},
            "largest_psd_block": max(block_sizes),
            "stored_nonzero_psd_upper_entries": psd_entries,
            "psd_nonzero_coefficients": psd_nonzeros,
            "equality_generation": dict(sorted(self.eq_stats.items())),
            "omissions": [
                "78-column exact-derivative augmentation",
                "higher-degree and further shift constraints",
                "compactness and bare traces of powers of T",
                "optimization and any proof of the target",
            ],
        }

    def json(self) -> dict:
        variables = [
            {"id": self.variable_id(functional, word),
             "functional": functional, "word_id": index}
            for functional in ("phi", "psi")
            for index, word in enumerate(self.words)
        ]
        return {
            "schema": "polya-trace-sdp/v1",
            "description": "Exact rational necessary-condition relaxation",
            "metadata": {
                "solver_called": False,
                "eta": [ETA.numerator, ETA.denominator],
                "coordinate_scale_L": COORDINATE_SCALE,
                "coordinate_norm_squared_bound": [1, 2],
                "energy_shift": [1, 1],
                "counting_resolvent_threshold": [1, 2],
                "target": [TARGET.numerator, TARGET.denominator],
                "target_status": "unknown",
                "real_moments": "Justified by reflection averaging",
                "rotation_invariant": self.rotation_invariant,
                "rotation_reduction_status": (
                    "optimum-preserving symmetry reduction of the assembled base SDP"
                    if self.rotation_invariant else "not applied"),
                "word_identification": (
                    "word = reverse_star(word); nonzero-charge moments vanish"
                    if self.rotation_invariant else
                    "word = reverse_star(word) only"),
                "functional_definitions": {
                    "phi": "Tr(P W)/C", "psi": "Tr(B W)/C",
                    "B": "R-T*T_star", "C": "area/(4*pi)",
                },
                "external_requirements": [
                    "domain localization into the stated coordinate bound",
                    "the independently proved mass cut phi(1)<=3/2",
                    "shifted-trace/Fourier cuts psi(R^k)<=1/(k+1), k=1..4 (shift_cut.tex)",
                ],
            },
            "alphabet": [{"id": index, "name": name, "star": STAR[index],
                          "rotation_charge": CHARGES[index]}
                         for index, name in enumerate(SYMBOLS)],
            "common_words": [{"id": index, "letters": list(word)}
                             for index, word in enumerate(self.words)],
            "variables": variables,
            "objective": {"sense": "maximize", **self.moment("phi", I).json()},
            "equalities": self.equalities,
            "psd_blocks": self.psd_blocks,
            "summary": self.summary(),
            "encoding": {
                "rational": "[numerator,denominator] with positive denominator",
                "affine_terms": "[variable_id,numerator,denominator]",
                "equalities": "constant + sum(terms) = 0",
                "psd_entries": "constant + sum(terms); upper triangle mirrored",
            },
        }


@dataclass
class LinearReduction:
    free_original_ids: List[int]
    expressions: Dict[int, Affine]
    statistics: dict


def affine_from_json(row: dict) -> Affine:
    return Affine({variable: Q(numerator, denominator)
                   for variable, numerator, denominator in row["terms"]},
                  Q(*row["constant"]))


def substitute(expression: Affine, replacements: Dict[int, Affine]) -> Affine:
    result = Affine({}, expression.constant)
    for variable, coefficient in expression.terms.items():
        result = result.plus(replacements[variable].scaled(coefficient))
    return result


def reduce_linear_equalities(assembler: Assembler) -> LinearReduction:
    """Exact sparse row elimination and exact affine back-substitution.

    High-degree moments are eliminated first.  This retains the counting mass
    as a free coordinate when the equalities allow it.  The resulting mapping
    is checked against EVERY original equality with Fraction arithmetic.
    No PSD constraint is optimized or presumed feasible by this operation.
    """
    started = perf_counter()
    variable_count = 2 * len(assembler.words)
    priority = [(len(assembler.words[index % len(assembler.words)]), index)
                for index in range(variable_count)]
    rows = []
    max_numerator_bits = 0
    max_denominator_bits = 0

    def inspect(value: Fraction) -> None:
        nonlocal max_numerator_bits, max_denominator_bits
        max_numerator_bits = max(max_numerator_bits, abs(value.numerator).bit_length())
        max_denominator_bits = max(max_denominator_bits, value.denominator.bit_length())

    for equality in assembler.equalities:
        row = {variable: Q(numerator, denominator)
               for variable, numerator, denominator in equality["terms"]}
        if equality["constant"][0]:
            row[-1] = Q(*equality["constant"])
        for value in row.values():
            inspect(value)
        rows.append(row)
    rows.sort(key=lambda row: (len(row), tuple(sorted(row))))
    basis: Dict[int, Dict[int, Fraction]] = {}
    coefficient_updates = 0
    largest_working_row = 0
    redundant_rows = 0
    for source in rows:
        row = dict(source)
        largest_working_row = max(largest_working_row, len(row))
        while True:
            variables = [key for key in row if key >= 0]
            if not variables:
                if row.get(-1, Q(0)):
                    raise ValueError("Exact equality elimination found inconsistency")
                redundant_rows += 1
                break
            pivot = max(variables, key=lambda variable: priority[variable])
            coefficient = row[pivot]
            if pivot not in basis:
                row = {key: value / coefficient for key, value in row.items()}
                for value in row.values():
                    inspect(value)
                basis[pivot] = row
                break
            for key, value in basis[pivot].items():
                new_value = row.get(key, Q(0)) - coefficient * value
                inspect(new_value)
                coefficient_updates += 1
                if new_value:
                    row[key] = new_value
                else:
                    row.pop(key, None)
            largest_working_row = max(largest_working_row, len(row))

    free_ids = [index for index in range(variable_count) if index not in basis]
    expressions = {original: Affine({index: Q(1)})
                   for index, original in enumerate(free_ids)}
    for pivot in sorted(basis, key=lambda variable: priority[variable]):
        row = basis[pivot]
        expression = Affine({}, -row.get(-1, Q(0)))
        for variable, coefficient in row.items():
            if variable < 0 or variable == pivot:
                continue
            if variable not in expressions:
                raise AssertionError("Invalid exact elimination ordering")
            expression = expression.plus(expressions[variable].scaled(-coefficient))
        expressions[pivot] = expression
        inspect(expression.constant)
        for value in expression.terms.values():
            inspect(value)

    for equality in assembler.equalities:
        if not substitute(affine_from_json(equality), expressions).is_zero():
            raise AssertionError("Exact affine parameterization failed verification")
    phi_mass_id = assembler.variable_id("phi", EMPTY)
    psi_mass_id = assembler.variable_id("psi", EMPTY)
    if expressions[psi_mass_id].key() != Affine({}, Q(1)).key():
        raise AssertionError("The normalized psi mass was not preserved")
    statistics = {
        "method": "exact sparse Gaussian elimination and affine substitution",
        "optimization_performed": False,
        "consistent_linear_equalities": True,
        "original_variables": variable_count,
        "original_equalities": len(assembler.equalities),
        "rank": len(basis),
        "free_variables": len(free_ids),
        "redundant_equalities": redundant_rows,
        "phi_mass_is_free": phi_mass_id in free_ids,
        "phi_mass_forced_to_zero": expressions[phi_mass_id].is_zero(),
        "retained_echelon_nonzeros": sum(len(row) for row in basis.values()),
        "affine_reconstruction_nonzeros": sum(len(expr.terms)
                                                for expr in expressions.values()),
        "largest_working_row_nonzeros": largest_working_row,
        "coefficient_updates": coefficient_updates,
        "maximum_numerator_bits_observed": max_numerator_bits,
        "maximum_denominator_bits_observed": max_denominator_bits,
        "all_original_equalities_verified_exactly": True,
        "seconds": round(perf_counter() - started, 6),
    }
    return LinearReduction(free_ids, expressions, statistics)


def reduced_payload(payload: dict, reduction: LinearReduction) -> dict:
    """Return an equivalent affine substitution of the assembled SDP.

    This removes linear equalities.  It does not perform facial reduction of
    the PSD cones or remove all their forced null/repeated columns.
    """
    result = dict(payload)
    original_variables = payload["variables"]
    result["variables"] = [
        {**original_variables[original], "id": index,
         "original_variable_id": original}
        for index, original in enumerate(reduction.free_original_ids)
    ]
    result["objective"] = {
        "sense": payload["objective"]["sense"],
        **substitute(affine_from_json(payload["objective"]),
                     reduction.expressions).json(),
    }
    result["equalities"] = []
    blocks = []
    for block in payload["psd_blocks"]:
        entries = []
        for entry in block["upper_triangle"]:
            expression = substitute(affine_from_json(entry), reduction.expressions)
            if not expression.is_zero():
                entries.append({"row": entry["row"], "col": entry["col"],
                                **expression.json()})
        if entries:
            blocks.append({**block, "upper_triangle": entries})
    result["psd_blocks"] = blocks
    result["metadata"] = {
        **payload["metadata"],
        "linear_equalities_eliminated": True,
        "psd_facial_reduction_performed": False,
        "original_variable_count": len(original_variables),
        "original_equality_count": len(payload["equalities"]),
    }
    result["moment_reconstruction"] = [
        {"original_variable_id": index, **reduction.expressions[index].json()}
        for index in range(len(original_variables))
    ]
    result["linear_equality_analysis"] = reduction.statistics
    result["original_summary"] = payload["summary"]
    histogram = Counter(block["size"] for block in blocks)
    result["summary"] = {
        "kind": "equivalent exact affine reduction; no optimization",
        "target": payload["metadata"]["target"],
        "target_status": "unknown",
        "real_moment_variables": len(result["variables"]),
        "linear_equalities": 0,
        "psd_blocks": len(blocks),
        "psd_block_size_histogram": {str(size): histogram[size]
                                      for size in sorted(histogram)},
        "largest_psd_block": max(histogram),
        "stored_nonzero_psd_upper_entries": sum(len(block["upper_triangle"])
                                                for block in blocks),
        "psd_nonzero_coefficients": sum(len(entry["terms"])
                                         for block in blocks
                                         for entry in block["upper_triangle"]),
    }
    return result


def compress_common_kernels(payload: dict) -> dict:
    """Compress fixed common kernels and verify exact cone equivalence.

    Each matrix column is stacked over its row index and all affine
    coefficients (including the constant).  Sparse rational column elimination
    selects independent columns I and produces A(x)=K^T A(x)[I,I] K.  Because
    K[:,I]=I, this identity proves PSD equivalence in both directions.
    """
    started = perf_counter()
    stride = len(payload["variables"]) + 1
    total_dimension = 0
    total_kernel_dimension = 0
    changed_blocks = 0
    zero_diagonals = 0
    unresolved_zero_diagonals = 0
    verified_blocks = 0
    maximum_coefficient_bits = 0
    output_blocks = []

    def inspect(value: Fraction) -> None:
        nonlocal maximum_coefficient_bits
        maximum_coefficient_bits = max(
            maximum_coefficient_bits, abs(value.numerator).bit_length(),
            value.denominator.bit_length())

    def subtract_sparse(vector: dict, other: dict, multiplier: Fraction) -> None:
        for key, value in other.items():
            updated = vector.get(key, Q(0)) - multiplier * value
            inspect(updated)
            if updated:
                vector[key] = updated
            else:
                vector.pop(key, None)

    for block in payload["psd_blocks"]:
        size = block["size"]
        matrix = [[Affine({}) for _ in range(size)] for _ in range(size)]
        for entry in block["upper_triangle"]:
            value = affine_from_json(entry)
            matrix[entry["row"]][entry["col"]] = value
            matrix[entry["col"]][entry["row"]] = value
        for index in range(size):
            if matrix[index][index].is_zero():
                zero_diagonals += 1
                if any(not value.is_zero() for value in matrix[index]):
                    unresolved_zero_diagonals += 1
        columns = []
        for col in range(size):
            vector = {}
            for row in range(size):
                value = matrix[row][col]
                if value.constant:
                    vector[row * stride] = value.constant
                for variable, coefficient in value.terms.items():
                    vector[row * stride + variable + 1] = coefficient
            columns.append(vector)
        basis = {}
        selected = []
        representations = {}
        for col, source in enumerate(columns):
            vector = dict(source)
            combination = {col: Q(1)}
            independent = False
            while vector:
                pivot = min(vector)
                coefficient = vector[pivot]
                if pivot not in basis:
                    vector = {key: value / coefficient for key, value in vector.items()}
                    combination = {key: value / coefficient
                                   for key, value in combination.items()}
                    for value in (*vector.values(), *combination.values()):
                        inspect(value)
                    basis[pivot] = (vector, combination)
                    selected.append(col)
                    representations[col] = {col: Q(1)}
                    independent = True
                    break
                previous_vector, previous_combination = basis[pivot]
                subtract_sparse(vector, previous_vector, coefficient)
                subtract_sparse(combination, previous_combination, coefficient)
            if not independent:
                if combination.get(col) != 1:
                    raise AssertionError("Invalid coefficient-column elimination")
                representations[col] = {index: -value
                                        for index, value in combination.items()
                                        if index != col and value}
        rank = len(selected)
        if rank == 0:
            if any(not value.is_zero() for row in matrix for value in row):
                raise AssertionError("Nonzero matrix had zero coefficient rank")
            continue
        selected_index = {original: index for index, original in enumerate(selected)}
        k_columns = []
        for col in range(size):
            representation = representations[col]
            if any(index not in selected_index for index in representation):
                raise AssertionError("Column reconstruction used an unselected column")
            k_columns.append({selected_index[index]: value
                              for index, value in representation.items()})
        for index, original in enumerate(selected):
            if k_columns[original] != {index: Q(1)}:
                raise AssertionError("K does not contain the required identity columns")
        # Verify the full quadratic reconstruction, not only its column span.
        # Equality of Affine expressions checks every variable and the constant.
        for row in range(size):
            for col in range(row, size):
                reconstructed = Affine({})
                for left, left_value in k_columns[row].items():
                    for right, right_value in k_columns[col].items():
                        reconstructed = reconstructed.plus(
                            matrix[selected[left]][selected[right]]
                            .scaled(left_value * right_value))
                if not reconstructed.minus(matrix[row][col]).is_zero():
                    raise AssertionError("Exact PSD factorization failed")
        entries = []
        for row, original_row in enumerate(selected):
            for col in range(row, rank):
                value = matrix[original_row][selected[col]]
                if not value.is_zero():
                    entries.append({"row": row, "col": col, **value.json()})
        k_entries = [
            [row, col, value.numerator, value.denominator]
            for col, values in enumerate(k_columns)
            for row, value in sorted(values.items())
        ]
        output_blocks.append({
            **block,
            "size": rank,
            "upper_triangle": entries,
            "common_kernel_reconstruction": {
                "original_size": size,
                "retained_principal_indices": selected,
                "K_shape": [rank, size],
                "K_entries": k_entries,
                "factorization": "A(x) = transpose(K) * A(x)[I,I] * K",
                "identity_columns": "K[:,I] = identity",
                "every_affine_coefficient_verified_exactly": True,
            },
        })
        total_dimension += size
        total_kernel_dimension += size - rank
        changed_blocks += int(rank != size)
        verified_blocks += 1
    statistics = {
        "method": "exact common-kernel compression by coefficient-column elimination",
        "optimization_performed": False,
        "PSD_equivalence_verified_for_every_affine_coefficient": True,
        "verified_blocks": verified_blocks,
        "blocks_with_removed_common_kernel": changed_blocks,
        "total_original_matrix_dimension": total_dimension,
        "removed_common_kernel_dimension": total_kernel_dimension,
        "identically_zero_diagonals_before_compression": zero_diagonals,
        "zero_diagonals_with_nonzero_offdiagonal": unresolved_zero_diagonals,
        "maximum_coefficient_bits_observed": maximum_coefficient_bits,
        "seconds": round(perf_counter() - started, 6),
        "strict_feasibility_established": False,
    }
    result = dict(payload)
    result["psd_blocks"] = output_blocks
    result["metadata"] = {
        **payload["metadata"],
        "common_kernel_compression_performed": True,
        "psd_facial_reduction_performed": "fixed common kernels only",
    }
    result["common_kernel_analysis"] = statistics
    result["pre_kernel_summary"] = payload["summary"]
    histogram = Counter(block["size"] for block in output_blocks)
    result["summary"] = {
        **payload["summary"],
        "kind": "equivalent symmetry, affine, and common-kernel reductions; no optimization",
        "psd_blocks": len(output_blocks),
        "psd_block_size_histogram": {str(size): histogram[size]
                                      for size in sorted(histogram)},
        "largest_psd_block": max(histogram),
        "stored_nonzero_psd_upper_entries": sum(len(block["upper_triangle"])
                                                for block in output_blocks),
        "psd_nonzero_coefficients": sum(len(entry["terms"])
                                         for block in output_blocks
                                         for entry in block["upper_triangle"]),
    }
    return result


def main(argv: Sequence[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__,
                                     formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--output", type=Path,
                        help="write sparse exact-rational SDP JSON to this path")
    parser.add_argument("--pretty", action="store_true",
                        help="indent the output JSON; summary is always indented")
    parser.add_argument("--analyze-equalities", action="store_true",
                        help="report exact equality rank without changing the model")
    parser.add_argument("--reduce-equalities", action="store_true",
                        help="substitute exact free variables into the objective and PSD cones")
    parser.add_argument("--summary-output", type=Path,
                        help="also write the assembly summary as JSON")
    parser.add_argument("--rotation-invariant", action="store_true",
                        help="set nonzero-charge moments to zero and split PSD blocks")
    parser.add_argument("--compress-common-kernels", action="store_true",
                        help="with --reduce-equalities, exactly compress fixed PSD nullspaces")
    args = parser.parse_args(argv)
    if args.compress_common_kernels and not args.reduce_equalities:
        parser.error("--compress-common-kernels requires --reduce-equalities")
    start = perf_counter()
    assembler = Assembler(rotation_invariant=args.rotation_invariant)
    assembler.assemble()
    assembly_seconds = perf_counter() - start
    summary = assembler.summary()
    summary["assembly_seconds"] = round(assembly_seconds, 6)
    reduction = None
    if args.analyze_equalities or args.reduce_equalities:
        reduction = reduce_linear_equalities(assembler)
        summary["linear_equality_analysis"] = reduction.statistics
    payload = None
    if args.output is not None or args.reduce_equalities:
        payload = assembler.json()
        if args.reduce_equalities:
            payload = reduced_payload(payload, reduction)
            if args.compress_common_kernels:
                payload = compress_common_kernels(payload)
                summary["common_kernel_analysis"] = payload["common_kernel_analysis"]
            summary["reduced_output_model_counts"] = payload["summary"]
        elif reduction is not None:
            payload["linear_equality_analysis"] = reduction.statistics
    if args.output is not None:
        args.output.parent.mkdir(parents=True, exist_ok=True)
        with args.output.open("w", encoding="utf-8") as handle:
            json.dump(payload, handle,
                      indent=2 if args.pretty else None,
                      separators=None if args.pretty else (",", ":"),
                      allow_nan=False)
            handle.write("\n")
        summary["output_path"] = str(args.output.resolve())
        summary["output_bytes"] = args.output.stat().st_size
    if args.summary_output is not None:
        args.summary_output.parent.mkdir(parents=True, exist_ok=True)
        with args.summary_output.open("w", encoding="utf-8") as handle:
            json.dump(summary, handle, indent=2, sort_keys=True, allow_nan=False)
            handle.write("\n")
    print(json.dumps(summary, indent=2, sort_keys=True, allow_nan=False))
    return 0


if __name__ == "__main__":
    sys.exit(main())
