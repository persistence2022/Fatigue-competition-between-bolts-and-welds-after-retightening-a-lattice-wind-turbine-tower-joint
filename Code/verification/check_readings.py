import argparse
import json
from pathlib import Path
import numpy as np
import pandas as pd

BASE = Path(__file__).resolve().parents[1]
DATA = BASE / "competition" / "data"

def rates(key, fields):
    a = np.fromfile(DATA / (key + ".bin"), dtype="<f8").reshape(fields, -1)
    assert np.isfinite(a).all() and (a >= 0).all()
    return a

def horizons(p, q, blocks, shifts):
    prior = p.reshape(24, 10, len(shifts))
    after = q.reshape(prior.shape)
    allowance = 1 - blocks * prior
    assert allowance.min() > 0
    with np.errstate(divide="ignore"):
        retained = np.stack([(allowance / np.roll(after, -s, axis=2)).min(axis=(1,2))
                             for s in shifts], axis=1)
        reset = 1 / after.max(axis=(1,2))
    return retained, reset

def calculate():
    spec = json.loads((BASE / "competition" / "config.json").read_text(encoding="utf-8-sig"))
    tau = spec["tau"] + spec["tie"]
    names = spec["old"]
    m = rates("main_W3", len(names))
    other = np.hstack([rates(k, len(names)) for k in ("side_W3", "weld_DNV_normal")])
    table = pd.read_csv(BASE / "results" / "sensor_budget.csv")
    deg = np.arange(-180,180,spec["step"])
    delta = np.abs((deg[:,None] - deg[None,:] + 180) % 360 - 180)
    rows = []
    assert len(table) == 20736
    for (old, future, x), part in table.groupby(["old","future","x"], sort=False):
        a,b = names.index(old),names.index(future)
        blocks = x / max(m[a].max(),other[a].max())
        with np.errstate(divide="ignore"):
            cap = ((1 - blocks * other[a]) / other[b]).min()
        h, fresh = horizons(m[a], m[b], blocks, np.rint(deg/spec["step"]).astype(int))
        lo, hi = h.min(axis=1), h.max(axis=1)
        rivals = np.minimum(cap, np.where(np.eye(24,dtype=bool),np.inf,hi).min(axis=1))
        upper = np.minimum(fresh,rivals) / np.minimum(lo,rivals)
        j = upper.argmax() if upper.max() > 1 + spec["tie"] else m[a].argmax() // (10*len(deg))
        assert (part.target == j+1).all()
        ids = np.flatnonzero(np.arange(24)!=j)
        first, second = ids[np.argsort(lo[ids],kind="stable")[:2]]
        base = min(cap,lo[first])
        no_reading = min(base,fresh[j]) / min(base,hi[j])
        for radius, data in part.groupby("radius", sort=False):
            data = data.sort_values("centre")
            np.testing.assert_array_equal(data.centre,deg)
            window = delta <= radius
            observed_j = np.where(window,h[j],-np.inf).max(axis=1)
            observed_first = np.where(window,h[first],np.inf).min(axis=1)
            ceiling = np.minimum(min(cap,lo[second]),observed_first)
            values = np.full((24,len(deg)),no_reading)
            values[j] = min(base,fresh[j]) / np.minimum(base,observed_j)
            values[first] = np.minimum(ceiling,fresh[j]) / np.minimum(ceiling,hi[j])
            for estimate, expected in [(values[j],data.targetOnly),(values.max(axis=0),data.bestOne),
                                       (np.full(len(deg),no_reading),data.none)]:
                np.testing.assert_allclose(estimate,expected,rtol=1e-11,atol=1e-12)
                np.testing.assert_array_equal(estimate>tau,expected.to_numpy()>tau)
            certified = values>tau
            count = certified.sum(axis=1)
            chosen = j if count[j]==count.max() else count.argmax()
            rows.append([old,future,x,radius,j+1,chosen+1,int((data.none>tau).sum()),count[j],
                         count.max(),certified.any(axis=0).sum(),int((data.allKnown>tau).sum()),*count])
    keys = "old future x radius target chosen noReading targetOnly fixedLocation reportWise allReported".split()
    out = pd.DataFrame(rows, columns=keys+[f"bolt{k:02d}" for k in range(1,25)])
    assert len(out)==144 and len(out.drop_duplicates(keys[:4]))==144
    return out

def compare_locations(table):
    columns = [f"bolt{k:02d}" for k in range(1, 25)]
    counts = table[columns].to_numpy(dtype=np.int64)
    assert counts.shape == (144, 24) and np.all((counts >= 0) & (counts <= 144))
    totals = counts.sum(axis=0)
    best = counts.max(axis=1)
    np.testing.assert_array_equal(best, table["fixedLocation"])
    rule = {"W225": 4, "L0": 3, "L1": 3}
    assert set(table["old"]) == set(rule)
    fixed = table["old"].map(rule).to_numpy(dtype=np.int64)
    by_field = counts[np.arange(len(table)), fixed - 1]
    np.testing.assert_array_equal(by_field, best)
    np.testing.assert_array_equal(by_field, table["targetOnly"])
    assert np.all(best <= table["reportWise"].to_numpy())
    unique = (counts == best[:, None]).sum(axis=1) == 1
    print("Report centres covered by each single location across all groups")
    print(pd.Series(totals, index=columns).to_string())
    print("Best common location", columns[totals.argmax()], "coverage", int(totals.max()))
    for field, bolt in rule.items():
        mask = (table["old"] == field).to_numpy()
        print(field, columns[bolt - 1], "groups", int(mask.sum()), "unique optima", int(unique[mask].sum()),
              "coverage", int(by_field[mask].sum()))
    print("Prior field only", int(by_field.sum()), "group optimum", int(best.sum()),
          "report dependent", int(table["reportWise"].sum()))

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description='Count admissible report centres for every fixed reading position.')
    args=parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions to run numerical checks.")
    target=BASE / "results" / "reading_locations.csv"
    result=calculate()
    supplied=pd.read_csv(target)
    keys=["old","future","x","radius"]
    pd.testing.assert_frame_equal(result.set_index(keys).sort_index(),supplied.set_index(keys).sort_index(),
                                  check_dtype=False,check_exact=True)
    print(result.iloc[:,6:11].sum().to_string())
    compare_locations(supplied)
