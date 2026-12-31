"""Exercise the actual standalone CPU entry points with independent geometry oracles."""
import json
import math
import pathlib
import random
import struct
import subprocess
import sys
import tempfile
from fractions import Fraction


def encode_rows(rows):
    # Futhark binary format v2, rank two, little-endian binary64.
    assert all(len(row) == 3 for row in rows)
    flat = [float(value) for row in rows for value in row]
    return b"b\x02\x02 f64" + struct.pack("<QQ", len(rows), 3) + struct.pack(
        "<" + "d" * len(flat), *flat
    )


def decode_arrays(payload, shapes):
    offset = 0
    results = []
    for tag, shape in shapes:
        # Some executable versions put whitespace between binary results.
        while offset < len(payload) and payload[offset] in b" \r\n\t":
            offset += 1
        assert payload[offset:offset+3] == b"b\x02" + bytes([len(shape)])
        assert payload[offset+3:offset+7] == tag
        offset += 7
        actual_shape = struct.unpack_from("<" + "Q" * len(shape), payload, offset)
        offset += 8 * len(shape)
        assert actual_shape == shape, (actual_shape, shape)
        count = math.prod(shape)
        fmt = "q" if tag == b" i64" else "d"
        values = struct.unpack_from("<" + fmt * count, payload, offset)
        offset += 8 * count
        if len(shape) == 2:
            values = tuple(values[i:i+shape[1]] for i in range(0, count, shape[1]))
        results.append(values)
    assert not payload[offset:].strip(), "unexpected trailing output"
    return results


def run(exe, entry, inputs, shapes, cwd):
    payload = b"".join(encode_rows(rows) for rows in inputs)
    process = subprocess.run([exe, "-e", entry, "-b"], input=payload, cwd=cwd,
                             capture_output=True, timeout=20, check=False)
    assert process.returncode == 0, process.stderr.decode(errors="replace")
    return decode_arrays(process.stdout, shapes)


def box_query(exe, points, boxes, cwd):
    n = len(points)
    shapes = [(b" i64", (n,)), (b" f64", (n,)), (b" i64", (n,)), (b" i64", (n,))]
    return run(exe, "fut_nearest_boxes",
               [points, [b[0] for b in boxes], [b[1] for b in boxes]], shapes, cwd)


def triangle_query(exe, points, tris, cwd):
    n = len(points)
    shapes = [(b" i64", (n,)), (b" f64", (n,)), (b" f64", (n,3)),
              (b" i64", (n,)), (b" i64", (n,))]
    return run(exe, "fut_nearest_lattice_triangles",
               [points, [t[0] for t in tris], [t[1] for t in tris], [t[2] for t in tris]],
               shapes, cwd)


def box_distance(point, box):
    lo, hi = box
    return math.hypot(*(max(0.0, a-x, x-b) for x,a,b in zip(point,lo,hi)))


def close(actual, expected, absolute=1e-10):
    assert math.isfinite(actual) and math.isclose(
        actual, expected, rel_tol=2e-12, abs_tol=absolute
    ), (actual, expected)


def check_box_oracle(exe, points, boxes, cwd):
    indices, distances, evaluations, visits = box_query(exe, points, boxes, cwd)
    for i, point in enumerate(points):
        expected = min(range(len(boxes)), key=lambda j:(box_distance(point, boxes[j]),j))
        assert indices[i] == expected
        close(distances[i], box_distance(point, boxes[expected]))
        assert 1 <= evaluations[i] <= len(boxes)
        assert 1 <= visits[i] <= 2*len(boxes)-1
    return evaluations, visits


def vec_sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def sqdist(a,b):
    delta = vec_sub(a,b)
    return dot(delta, delta)


def segment_projection(p,a,b):
    ab = vec_sub(b,a)
    length = dot(ab,ab)
    t = Fraction(dot(vec_sub(p,a), ab), length) if length else Fraction(0)
    t = max(Fraction(0), min(Fraction(1), t))
    return tuple(x+t*y for x,y in zip(a,ab))


def triangle_projection(p, triangle):
    # Independent plane projection / edge minimization, in exact rationals.
    # This is not the implementation's seven-region branch classification.
    a,b,c = triangle
    ab,ac,ap = vec_sub(b,a),vec_sub(c,a),vec_sub(p,a)
    aa,bb,cc = dot(ab,ab),dot(ab,ac),dot(ac,ac)
    det = aa*cc-bb*bb
    if det:
        d,e = dot(ap,ab),dot(ap,ac)
        u,v = Fraction(cc*d-bb*e,det),Fraction(aa*e-bb*d,det)
        if u >= 0 and v >= 0 and u+v <= 1:
            q = tuple(x+u*y+v*z for x,y,z in zip(a,ab,ac))
            return sqdist(p,q),q
    qs = [segment_projection(p,x,y) for x,y in [(a,b),(b,c),(c,a)]]
    q = min(qs,key=lambda v:sqdist(p,v))
    return sqdist(p,q),q


def check_triangle_oracle(exe, points, triangles, cwd):
    indices, distances, closest, evaluations, visits = triangle_query(exe, points, triangles, cwd)
    ties = 0
    for i, point in enumerate(points):
        oracle = [triangle_projection(point,t) for t in triangles]
        minimum = min(row[0] for row in oracle)
        minimizers = [j for j,row in enumerate(oracle) if row[0] == minimum]
        ties += len(minimizers) > 1
        # Floating projection rounding may distinguish exact real ties;
        # exact identical geometry is checked separately for stable index 0.
        index = indices[i]
        assert index in minimizers, (point,index,minimizers)
        squared, projected = oracle[index]
        close(distances[i], math.sqrt(float(squared)))
        for actual, expected in zip(closest[i], projected):
            close(actual, float(expected))
        assert 1 <= evaluations[i] <= len(triangles)
        assert 1 <= visits[i] <= 2*len(triangles)-1
    return evaluations, visits, ties


def main():
    box_exe, triangle_exe = map(lambda p:str(pathlib.Path(p).resolve()), sys.argv[1:3])
    rng = random.Random(8675309)
    receipt = {}
    with tempfile.TemporaryDirectory() as cwd:
        boxes = [((i*8,-1,-1),(i*8+1,1,1)) for i in range(256)]
        points = [(i*8+0.5,0,0) for i in range(256)]
        ev,nv = check_box_oracle(box_exe,points,boxes,cwd)
        assert sum(ev) <= 512 and max(nv) <= 17
        receipt["box_grid"] = dict(queries=256,literal_evaluations=65536,
                                   leaf_evaluations=sum(ev),node_visits=sum(nv))
        odd = boxes[:63]
        rng.shuffle(odd)
        probes = [(i*4-1.5,2,-3) for i in range(127)]
        check_box_oracle(box_exe,probes,odd,cwd)
        overlap = [((-1,-1,-1),(1,1,1))]*31
        assert box_query(box_exe,[(0,0,0)],overlap,cwd) == [
            (0,),(0.0,),(31,),(61,)
        ]
        origin = [((0,0,0),(0,0,0))]
        small = box_query(box_exe,[(3e-200,4e-200,0)],origin,cwd)
        close(small[1][0],5e-200,absolute=0.0)
        assert small[1][0] > 0
        large = box_query(box_exe,[(1e150,0,0)],origin,cwd)
        close(large[1][0],1e150,absolute=0.0)
        assert box_query(box_exe,[(1e151,0,0)],origin,cwd) == [(-1,),(0.0,),(0,),(0,)]
        assert box_query(box_exe,[(0,0,0)],[((1,0,0),(0,0,0))],cwd) == [(-1,),(0.0,),(0,),(0,)]
        assert box_query(box_exe,[(0,0,0)],[],cwd) == [(-1,),(0.0,),(0,),(0,)]
        assert box_query(box_exe,[],origin,cwd) == [(),(),(),()]

        tris = [((i*4-512,0,0),(i*4-511,0,0),(i*4-512,1,0)) for i in range(256)]
        points = [(i*4-512,0,1) for i in range(256)]
        ev,nv,ties = check_triangle_oracle(triangle_exe,points,tris,cwd)
        assert sum(ev) <= 512 and max(nv) <= 17 and ties == 0
        receipt["triangle_grid"] = dict(queries=256,literal_evaluations=65536,
                                        leaf_evaluations=sum(ev),node_visits=sum(nv))
        # Non-disjoint arbitrary bounded integer triangles; include collapsed edges.
        def rand_point():
            return tuple(rng.randint(-12,12) for _ in range(3))
        mixed = [(rand_point(),rand_point(),rand_point()) for _ in range(21)]
        mixed.extend([((0,0,0),(2,0,0),(2,0,0)),((3,3,3),(3,3,3),(3,3,3))])
        probes = [rand_point() for _ in range(128)]
        _,_,ties1 = check_triangle_oracle(triangle_exe,probes,mixed,cwd)
        shuffled = mixed[:]
        rng.shuffle(shuffled)
        _,_,ties2 = check_triangle_oracle(triangle_exe,probes,shuffled,cwd)
        assert ties1 == ties2
        receipt["mixed_rational"] = dict(queries=2*len(probes),triangles=len(mixed),
                                         exact_real_ties=ties1+ties2)
        degenerate = ((0,0,0),(2,0,0),(2,0,0))
        assert triangle_query(triangle_exe,[(1,1,0)],[degenerate]*31,cwd) == [
            (0,),(1.0,),((1.0,0.0,0.0),),(31,),(61,)
        ]
        area = ((0,0,0),(4,0,0),(0,4,0))
        wide = ((-1024,-1024,-1024),(1024,-1024,-1024),(-1024,1024,-1024))
        check_triangle_oracle(triangle_exe,[(1,1,3),(-1,-1,1024)],[area,wide],cwd)
        check_triangle_oracle(triangle_exe,[(-1,-1,1024)],[wide],cwd)
        invalid = triangle_query(triangle_exe,[(0.5,0,0),(1025,0,0),(1,1,3)],[area],cwd)
        assert invalid[0] == (-1,-1,0) and invalid[3][:2] == (0,0)
        assert invalid[2][:2] == ((0.0,0.0,0.0),)*2
        assert invalid[1][:2] == (0.0,0.0) and invalid[4][:2] == (0,0)
        bad = ((0.0,0.0,0.0),(0.5,0.0,0.0),(0.0,1.0,0.0))
        sentinel = [(-1,),(0.0,),((0.0,0.0,0.0),),(0,),(0,)]
        assert triangle_query(triangle_exe,[(0,0,0)],[area,bad],cwd) == sentinel
        assert triangle_query(triangle_exe,[(0,0,0)],[],cwd) == sentinel
        assert triangle_query(triangle_exe,[],[area],cwd) == [(),(),(),(),()]

        # Wrong dynamic shape cannot produce a normal output tuple.
        malformed = subprocess.run([box_exe,"-e","fut_nearest_boxes","-b"],
            input=encode_rows([(0,0,0)])+encode_rows([(0,0,0)])+encode_rows([]),
            capture_output=True,cwd=cwd,timeout=20,check=False)
        assert malformed.returncode != 0 and not malformed.stdout
        receipt["shape_rejection"] = True
    print(json.dumps(receipt, sort_keys=True))


if __name__ == "__main__":
    main()
