#!/usr/bin/env python3
"""Export, then independently parse, the original product certificate's tree.

Only instrumentation is added to a temporary copy of the original verifier.
The resulting tree is evidence for replay, not a replacement for re-evaluating
its bounds. See tree-format.json for the format and verification boundary.
"""
from pathlib import Path
import gzip
import hashlib
import json
import struct
import subprocess
import tempfile


def replace_once(source: str, old: str, new: str) -> str:
    if source.count(old) != 1:
        raise ValueError(f"Expected exactly one instrumentation location: {old}")
    return source.replace(old, new, 1)


def main() -> None:
    out = Path(__file__).resolve().parent
    original = out.parents[1]/"2026-09-11-proof-synthesis/certificates/polya_multishift_certificate.cpp"
    source = original.read_text()
    modified = replace_once(source, "product_mode=!(argc>1", """assert(argc==3);
 std::ofstream tree(argv[2],std::ios::binary);assert(tree);
 auto node=[&](unsigned char kind,L value=0){
  tree.put((char)kind);
  if(kind==0){unsigned long long u=(unsigned long long)value;
   for(unsigned i=0;i<8;++i)tree.put((char)((u>>(8*i))&255));}
  assert(tree);
 };
 product_mode=!(argc>1""")
    modified = replace_once(modified, "{++accepted;maxdepth=", "{node(0,bound);++accepted;maxdepth=")
    modified = replace_once(modified, "if(qw>=sw){L mid=", "if(qw>=sw){node(1);L mid=")
    modified = replace_once(modified, "else{L mid=(b.s0", "else{node(2);L mid=(b.s0")
    with tempfile.TemporaryDirectory(prefix="polya-tree-") as temporary:
        tmp = Path(temporary)
        cpp, binary, tree = tmp/"instrumented.cpp", tmp/"certificate", tmp/"tree.bin"
        cpp.write_text(modified)
        subprocess.run(["clang++", "-O2", "-std=c++17", "-fsanitize=undefined,integer",
                        "-fno-sanitize-recover=all", str(cpp), "-o", str(binary)], check=True)
        run = subprocess.run([str(binary), "--product", str(tree)], capture_output=True, text=True, check=True)
        (out/"tree-export-run.txt").write_text(run.stdout+run.stderr)
        raw = tree.read_bytes()
    # Independently replay the preorder stream, reconstructing every rectangle.
    S = 2**40
    stack = [(0, 2*S, 0, S, 0)]
    position = leaves = nodes = depth = q_zero = s_zero = 0
    minimum = None
    boxes_hash = hashlib.sha256()
    while stack:
        q0, q1, s0, s1, d = stack.pop()
        code = raw[position]
        position += 1
        nodes += 1
        if code == 0:
            bound = struct.unpack_from("<q", raw, position)[0]
            position += 8
            if 500*bound+S < 0:
                raise ValueError("Invalid stored acceptance bound")
            leaves += 1
            depth = max(depth, d)
            minimum = bound if minimum is None else min(minimum, bound)
            q_zero += q0 == 0
            s_zero += s0 == 0
            boxes_hash.update(struct.pack("<qqqqq", q0, q1, s0, s1, bound))
        elif code == 1:
            mid = (q0+q1)//2
            if not q0 < mid < q1:
                raise ValueError("Degenerate q bisection")
            stack.extend([(mid, q1, s0, s1, d+1), (q0, mid, s0, s1, d+1)])
        elif code == 2:
            mid = (s0+s1)//2
            if not s0 < mid < s1:
                raise ValueError("Degenerate s bisection")
            stack.extend([(q0, q1, mid, s1, d+1), (q0, q1, s0, mid, d+1)])
        else:
            raise ValueError("Unknown node tag")
    if position != len(raw) or nodes != 2*leaves-1:
        raise ValueError("Tree has missing, trailing, or unaccounted records")
    if (nodes, leaves, depth) != (2202367, 1101184, 30):
        raise ValueError("Instrumented result differs from unmodified product run")
    compressed = gzip.compress(raw, compresslevel=9, mtime=0)
    (out/"original-product-tree.bin.gz").write_bytes(compressed)
    metadata = {
        "original_source_sha256": hashlib.sha256(source.encode()).hexdigest(),
        "instrumented_source_sha256": hashlib.sha256(modified.encode()).hexdigest(),
        "format": "Gzip-compressed preorder binary tree. Tags: 0 leaf followed by 8-byte little-endian signed bound; 1 midpoint split in q; 2 midpoint split in s. Lower child precedes upper child. Coordinates are implicit from root and floor midpoint splits.",
        "scale": S, "root_scaled_coordinates": [0, 2*S, 0, S],
        "bound_meaning": "Stored integer is original lower_bound(box); certified residual is at least bound/scale, accepted iff 500*bound+scale>=0.",
        "nodes": nodes, "leaves": leaves, "maximum_depth": depth,
        "leaves_touching_q_zero": q_zero, "leaves_touching_s_zero": s_zero,
        "minimum_stored_bound": minimum,
        "raw_bytes": len(raw), "compressed_bytes": len(compressed),
        "raw_sha256": hashlib.sha256(raw).hexdigest(),
        "gzip_sha256": hashlib.sha256(compressed).hexdigest(),
        "reconstructed_boxes_and_bounds_sha256": boxes_hash.hexdigest(),
        "parsed_checks": "Tree entirely consumed; nondegenerate midpoint splits cover root; all leaf acceptance tests pass; counts and depth match original run.",
        "boundary": "Parser checks coverage and recorded inequalities only. It does not re-evaluate analytic residual bounds or constitute Lean kernel verification. Source instrumentation is reproduced by export_original_tree.py.",
    }
    (out/"tree-format.json").write_text(json.dumps(metadata, indent=2)+"\n")
    print(json.dumps(metadata, indent=2))


if __name__ == "__main__":
    main()
