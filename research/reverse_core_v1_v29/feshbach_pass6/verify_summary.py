#!/usr/bin/env python3
"""Arithmetic consistency only. Does not re-evaluate original amplitudes."""
import json
from pathlib import Path
from fractions import Fraction
s=json.loads(Path(__file__).with_name("SUMMARY.json").read_text())
a=s["simultaneous"];b=s["residual"];i=s["individual"]
assert len(set(a["order"]))==98
assert set(a["order"]).isdisjoint(b["ids"])
assert sorted(a["order"]+b["ids"])==list(range(118))
assert a["rows"]+b["rows"]==31280
assert a["output_dim"]+b["dim"]==190201856
assert a["input_dim"]-a["output_dim"]==b["selected_source_kernel_dim"]
assert 3664-3328==192+(192-48)
assert sum(x["minors"] for x in i["new"])==176
assert all(Fraction(x["lower"])>0 for x in i["new"])
assert not s["full_kernel_proved"]
print("PASS summary arithmetic; external interval/support certificates required.")
