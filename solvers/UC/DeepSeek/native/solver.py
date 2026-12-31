#!/usr/bin/env python3
import json
import math
import os
import sys
import tempfile
import time
from collections import defaultdict
from pathlib import Path

import gurobipy as gp


def _log(message):
    if os.environ.get("SCUC_DEBUG"):
        print(message, file=sys.stderr, flush=True)


def _remaining(deadline):
    return max(0.0, deadline - time.monotonic())


def _atomic_write(path, values):
    target = Path(path)
    target.parent.mkdir(parents=True, exist_ok=True)
    fd, tmp_name = tempfile.mkstemp(
        prefix=target.name + ".", suffix=".tmp", dir=str(target.parent)
    )
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            json.dump(values, handle, separators=(",", ":"), allow_nan=False)
            handle.flush()
            os.fsync(handle.fileno())
        os.chmod(tmp_name, 0o644)
        os.replace(tmp_name, target)
    except BaseException:
        try:
            os.unlink(tmp_name)
        except OSError:
            pass
        raise


def _scan_mps_network(model_path, time_values):
    headers = {
        b"NAME",
        b"ROWS",
        b"COLUMNS",
        b"RHS",
        b"RANGES",
        b"BOUNDS",
        b"ENDATA",
    }
    time_set = set(time_values)
    ref_time = time_values[0]
    obj_rows = set()
    ref_cols = {}
    p_raw = {}
    seen_by_time = {t: set() for t in time_values}
    matrix_identical = True
    unsupported = False
    section = b""
    current_var = None
    current_entries = None

    def flush_column(var_name, entries):
        nonlocal matrix_identical, unsupported
        if not var_name or entries is None:
            return
        first = var_name[:1]
        if first == b"p":
            if not var_name.startswith(b"p["):
                return
            text = var_name.decode()
            comma = text.index(",")
            gen_id = int(text[2:comma])
            time_id = int(text[comma + 1 : -1])
            if time_id not in time_set:
                unsupported = True
                return
            terms = []
            for row_name, coef in entries:
                if row_name in obj_rows:
                    continue
                first_row = row_name[:1]
                if first_row == b"b" and b"[" in row_name:
                    bracket = row_name.index(b"[")
                    row_time = int(row_name[1:bracket])
                    bus_id = int(row_name[bracket + 1 : -1])
                    if row_time != time_id:
                        unsupported = True
                    terms.append((bus_id, coef))
                elif first_row == b"R":
                    continue
                else:
                    unsupported = True
            terms.sort()
            p_raw[(gen_id, time_id)] = tuple(terms)
            return
        if first not in (b"f", b"o", b"d") or b"[" not in var_name:
            return
        text = var_name.decode()
        bracket = text.index("[")
        family = text[0]
        time_id = int(text[1:bracket])
        element_id = int(text[bracket + 1 : -1])
        if time_id not in time_set:
            unsupported = True
            return
        normalized = []
        for row_name, coef in entries:
            if row_name in obj_rows:
                continue
            first_row = row_name[:1]
            if first_row not in (b"b", b"v", b"l") or b"[" not in row_name:
                unsupported = True
                continue
            row_bracket = row_name.index(b"[")
            row_time = int(row_name[1:row_bracket])
            row_id = int(row_name[row_bracket + 1 : -1])
            if row_time != time_id:
                unsupported = True
            normalized.append((first_row[0], row_id, coef))
        normalized.sort(key=lambda item: (item[0], item[1]))
        normalized = tuple(normalized)
        key = (family, element_id)
        if time_id == ref_time:
            ref_cols[key] = normalized
        elif ref_cols.get(key) != normalized:
            matrix_identical = False
        seen_by_time[time_id].add((family, element_id))

    with open(model_path, "rb") as handle:
        for line in handle:
            stripped = line.strip()
            if not stripped or stripped.startswith(b"*"):
                continue
            if not line[:1].isspace():
                token = stripped.split(None, 1)[0]
                if token in headers:
                    section = token
                    continue
            if section == b"ROWS":
                parts = stripped.split()
                if len(parts) >= 2 and parts[0] == b"N":
                    obj_rows.add(parts[1])
            elif section == b"RANGES":
                unsupported = True
            elif section == b"COLUMNS":
                parts = stripped.split()
                if not parts or parts[0] == b"MARKER":
                    continue
                var_name = parts[0]
                if var_name != current_var:
                    flush_column(current_var, current_entries)
                    current_var = var_name
                    if var_name[:1] in (b"p", b"f", b"o", b"d"):
                        current_entries = []
                    else:
                        current_entries = None
                if current_entries is not None:
                    for index in range(1, len(parts) - 1, 2):
                        current_entries.append(
                            (parts[index], float(parts[index + 1]))
                        )
    flush_column(current_var, current_entries)

    ref_seen = seen_by_time[ref_time]
    for time_id in time_values:
        if seen_by_time[time_id] != ref_seen:
            matrix_identical = False
    return ref_cols, p_raw, matrix_identical, unsupported


def _parse_network_var_name(name):
    if not name or name[0] not in "fod" or "[" not in name:
        return None
    bracket = name.index("[")
    return name[0], int(name[1:bracket]), int(name[bracket + 1 : -1])


def _parse_network_con_name(name):
    if not name or name[0] not in "bvl" or "[" not in name:
        return None
    bracket = name.index("[")
    if not name[1:bracket].isdigit() or not name[bracket + 1 : -1].isdigit():
        return None
    return name[0], int(name[1:bracket]), int(name[bracket + 1 : -1])


def _collect_gurobi_structure(m):
    var_objects = m.getVars()
    con_objects = m.getConstrs()
    var_names = m.getAttr("VarName")
    constr_names = m.getAttr("ConstrName")
    return {
        "vlist": var_objects,
        "clist": con_objects,
        "vnames": var_names,
        "cnames": constr_names,
        "vindex": {name: index for index, name in enumerate(var_names)},
        "vlb": m.getAttr("LB"),
        "vub": m.getAttr("UB"),
        "vobj": m.getAttr("Obj"),
        "vtype": m.getAttr("VType"),
        "csense": m.getAttr("Sense"),
        "crhs": m.getAttr("RHS"),
    }


def _prepare_benders(env, model_path, deadline):
    m = gp.read(model_path, env=env)
    m.update()
    base = _collect_gurobi_structure(m)
    vnames = base["vnames"]
    cnames = base["cnames"]
    vlb = base["vlb"]
    vub = base["vub"]
    vobj = base["vobj"]
    vtype = base["vtype"]
    vindex = base["vindex"]
    csense = base["csense"]
    crhs = base["crhs"]
    vlist = base["vlist"]
    clist = base["clist"]

    p_records = []
    f_records = []
    o_records = []
    d_records = []
    for index, name in enumerate(vnames):
        first = name[:1]
        if first == "p" and name.startswith("p["):
            text = name
            comma = text.index(",")
            gen_id = int(text[2:comma])
            time_id = int(text[comma + 1 : -1])
            p_records.append((gen_id, time_id, index))
        elif first in ("f", "o", "d"):
            parsed = _parse_network_var_name(name)
            if parsed is not None:
                family, time_id, element_id = parsed
                if family == "f":
                    f_records.append((time_id, element_id, index))
                elif family == "o":
                    o_records.append((time_id, element_id, index))
                else:
                    d_records.append((time_id, element_id, index))

    time_values = sorted({record[1] for record in p_records})
    gen_ids = sorted({record[0] for record in p_records})
    if not time_values or not gen_ids:
        raise RuntimeError("No commitment variables found")
    time_slot = {value: slot for slot, value in enumerate(time_values)}
    gen_slot = {value: slot for slot, value in enumerate(gen_ids)}
    num_times = len(time_values)
    num_gens = len(gen_ids)
    if len(p_records) != num_times * num_gens:
        raise RuntimeError("Incomplete generation variable grid")

    ref_cols, p_raw, matrix_identical, unsupported = _scan_mps_network(
        model_path, time_values
    )
    if unsupported or not matrix_identical:
        raise RuntimeError("Hourly network matrices are not identical")

    f_ids = sorted({key[1] for key in ref_cols if key[0] == "f"})
    o_ids = sorted({key[1] for key in ref_cols if key[0] == "o"})
    d_ids = sorted({key[1] for key in ref_cols if key[0] == "d"})
    f_slot = {value: slot for slot, value in enumerate(f_ids)}
    o_slot = {value: slot for slot, value in enumerate(o_ids)}
    d_slot = {value: slot for slot, value in enumerate(d_ids)}
    num_f = len(f_ids)
    num_o = len(o_ids)
    num_d = len(d_ids)
    if not num_f or not num_o or not num_d:
        raise RuntimeError("Missing network flow or slack variables")

    rows0 = defaultdict(list)
    for (family, element_id), entries in ref_cols.items():
        for kind_code, row_id, coef in entries:
            rows0[(kind_code, row_id)].append((family, element_id, coef))
    kind_to_code = {"b": ord("b"), "v": ord("v"), "l": ord("l")}
    row_keys = {}
    row_slot = {}
    for kind in ("b", "v", "l"):
        keys = sorted(row_id for code, row_id in rows0 if code == kind_to_code[kind])
        row_keys[kind] = keys
        row_slot[kind] = {value: slot for slot, value in enumerate(keys)}
    num_b = len(row_keys["b"])
    num_v = len(row_keys["v"])
    num_l = len(row_keys["l"])
    if not num_b or not num_v or not num_l:
        raise RuntimeError("Missing network constraints")

    p_var_objs = [[None] * num_gens for _ in range(num_times)]
    for gen_id, time_id, index in p_records:
        p_var_objs[time_slot[time_id]][gen_slot[gen_id]] = vlist[index]

    f_var_index = [[None] * num_f for _ in range(num_times)]
    o_var_index = [[None] * num_o for _ in range(num_times)]
    d_var_index = [[None] * num_d for _ in range(num_times)]
    for time_id, element_id, index in f_records:
        slots = time_slot.get(time_id)
        element = f_slot.get(element_id)
        if slots is None or element is None:
            unsupported = True
        else:
            f_var_index[slots][element] = index
    for time_id, element_id, index in o_records:
        slots = time_slot.get(time_id)
        element = o_slot.get(element_id)
        if slots is None or element is None:
            unsupported = True
        else:
            o_var_index[slots][element] = index
    for time_id, element_id, index in d_records:
        slots = time_slot.get(time_id)
        element = d_slot.get(element_id)
        if slots is None or element is None:
            unsupported = True
        else:
            d_var_index[slots][element] = index
    if unsupported:
        raise RuntimeError("Unexpected network element identifier")
    if any(value is None for row in f_var_index for value in row):
        raise RuntimeError("Incomplete flow variable grid")
    if any(value is None for row in o_var_index for value in row):
        raise RuntimeError("Incomplete overload variable grid")
    if any(value is None for row in d_var_index for value in row):
        raise RuntimeError("Incomplete curtailment variable grid")
    for grid in (f_var_index, o_var_index, d_var_index):
        for row in grid:
            if any(vtype[index] != "C" for index in row):
                raise RuntimeError("Network variables are not continuous")

    def gather_attrs(index_grid):
        lbs = []
        ubs = []
        objs = []
        for row in index_grid:
            lbs.append([vlb[index] for index in row])
            ubs.append([vub[index] for index in row])
            objs.append([vobj[index] for index in row])
        return lbs, ubs, objs

    f_lb, f_ub, f_obj = gather_attrs(f_var_index)
    o_lb, o_ub, o_obj = gather_attrs(o_var_index)
    d_lb, d_ub, d_obj = gather_attrs(d_var_index)

    rhs_vals = {
        "b": [[0.0] * num_b for _ in range(num_times)],
        "v": [[0.0] * num_v for _ in range(num_times)],
        "l": [[0.0] * num_l for _ in range(num_times)],
    }
    sense_vals = {
        "b": [["="] * num_b for _ in range(num_times)],
        "v": [["="] * num_v for _ in range(num_times)],
        "l": [["<"] * num_l for _ in range(num_times)],
    }
    net_con_indices = []
    found_rows = 0
    for con_index, name in enumerate(cnames):
        parsed = _parse_network_con_name(name)
        if parsed is None:
            continue
        kind, time_id, row_id = parsed
        time_pos = time_slot.get(time_id)
        slot = row_slot[kind].get(row_id)
        if time_pos is None or slot is None:
            raise RuntimeError("Unexpected network constraint")
        net_con_indices.append(con_index)
        rhs_vals[kind][time_pos][slot] = crhs[con_index]
        sense_vals[kind][time_pos][slot] = csense[con_index]
        found_rows += 1
    expected_rows = num_times * (num_b + num_v + num_l)
    if found_rows != expected_rows:
        raise RuntimeError("Network constraint count mismatch")

    net_var_indices = []
    for grid in (f_var_index, o_var_index, d_var_index):
        for row in grid:
            net_var_indices.extend(row)
    net_con_objects = [clist[index] for index in net_con_indices]
    net_var_objects = [vlist[index] for index in net_var_indices]

    pterms_hours = []
    for time_pos, time_id in enumerate(time_values):
        terms = [[] for _ in range(num_b)]
        for gen_pos, gen_id in enumerate(gen_ids):
            raw_terms = p_raw.get((gen_id, time_id))
            if raw_terms is None:
                raise RuntimeError("Missing bus injection entry")
            for bus_id, coef in raw_terms:
                bus_slot = row_slot["b"].get(bus_id)
                if bus_slot is None:
                    raise RuntimeError("Generation bus not found")
                terms[bus_slot].append((gen_pos, coef))
        pterms_hours.append(terms)

    b_rows_terms = []
    for row_id in row_keys["b"]:
        terms = rows0[(kind_to_code["b"], row_id)]
        p_terms = []
        d_terms = []
        f_terms = []
        for family, element_id, coef in terms:
            if family == "p":
                continue
            if family == "d":
                d_terms.append((d_slot[element_id], coef))
            elif family == "f":
                f_terms.append((f_slot[element_id], coef))
            else:
                raise RuntimeError("Unexpected bus balance term")
        b_rows_terms.append((p_terms, d_terms, f_terms))

    parent = list(range(num_b))

    def find(node):
        while parent[node] != node:
            parent[node] = parent[parent[node]]
            node = parent[node]
        return node

    def union(left, right):
        left_root = find(left)
        right_root = find(right)
        if left_root != right_root:
            parent[left_root] = right_root

    flow_incidence = defaultdict(list)
    for bus_slot, (_, _, f_terms) in enumerate(b_rows_terms):
        for edge_slot, coef in f_terms:
            flow_incidence[edge_slot].append((bus_slot, coef))
    for incident in flow_incidence.values():
        if len(incident) < 2:
            raise RuntimeError("Unsupported boundary flow")
        for index in range(1, len(incident)):
            union(incident[0][0], incident[index][0])
    for incident in flow_incidence.values():
        root = find(incident[0][0])
        for bus_slot, _ in incident:
            if find(bus_slot) != root:
                raise RuntimeError("Disconnected flow incidence")
        if abs(sum(coef for _, coef in incident)) > 1e-9:
            raise RuntimeError("Non-cancelling flow incidence")
    components_map = defaultdict(list)
    for bus_slot in range(num_b):
        components_map[find(bus_slot)].append(bus_slot)
    components = list(components_map.values())

    m.remove(net_con_objects)
    m.remove(net_var_objects)
    m.update()
    expected_master_vars = len(vnames) - len(net_var_indices)
    expected_master_cons = len(cnames) - len(net_con_indices)
    if m.NumVars != expected_master_vars or m.NumConstrs != expected_master_cons:
        raise RuntimeError("Failed to isolate commitment master")

    theta = m.addVars(num_times, lb=0.0, ub=gp.GRB.INFINITY, obj=1.0, name="theta")
    theta_list = [theta[index] for index in range(num_times)]
    m.update()

    margin = 1e-4
    for time_pos in range(num_times):
        rhs_b = rhs_vals["b"][time_pos]
        pterms_t = pterms_hours[time_pos]
        for component_index, component in enumerate(components):
            p_coeff = defaultdict(float)
            d_coeff = defaultdict(float)
            rhs_sum = 0.0
            for bus_slot in component:
                rhs_sum += rhs_b[bus_slot]
                for gen_pos, coef in pterms_t[bus_slot]:
                    p_coeff[gen_pos] += coef
                for d_pos, coef in b_rows_terms[bus_slot][1]:
                    d_coeff[d_pos] += coef
            d_min = 0.0
            d_max = 0.0
            for d_pos, coef in d_coeff.items():
                low_contrib = coef * d_lb[time_pos][d_pos]
                high_contrib = coef * d_ub[time_pos][d_pos]
                d_min += min(low_contrib, high_contrib)
                d_max += max(low_contrib, high_contrib)
            low_sp = rhs_sum - d_max
            high_sp = rhs_sum - d_min
            if high_sp - low_sp > 2.0 * margin:
                low_sp += margin
                high_sp -= margin
            expr = gp.quicksum(
                coef * p_var_objs[time_pos][gen_pos]
                for gen_pos, coef in p_coeff.items()
                if coef != 0.0
            )
            if not p_coeff:
                expr = gp.LinExpr()
            m.addConstr(
                expr >= low_sp, name=f"PBAL_L_{time_pos}_{component_index}"
            )
            m.addConstr(
                expr <= high_sp, name=f"PBAL_U_{time_pos}_{component_index}"
            )

    all_p_minus_one = True
    all_d_minus_one = True
    for time_pos in range(num_times):
        for terms in pterms_hours[time_pos]:
            for _, coef in terms:
                if abs(coef + 1.0) > 1e-12:
                    all_p_minus_one = False
        for _, d_terms, _ in b_rows_terms:
            for _, coef in d_terms:
                if abs(coef + 1.0) > 1e-12:
                    all_d_minus_one = False
    if all_p_minus_one and all_d_minus_one and len(components) == 1:
        for time_pos in range(num_times):
            cdmin = min(
                (
                    d_obj[time_pos][slot]
                    for slot in range(num_d)
                    if d_ub[time_pos][slot] > 1e-12 and d_obj[time_pos][slot] > 0.0
                ),
                default=0.0,
            )
            if cdmin > 0.0:
                total_load = -sum(rhs_vals["b"][time_pos])
                expr = theta_list[time_pos] + cdmin * gp.quicksum(
                    p_var_objs[time_pos]
                )
                m.addConstr(expr >= cdmin * total_load, name=f"INITIAL_{time_pos}")

    m.update()
    master_vars = m.getVars()
    master_theta_names = set(f"theta[{index}]" for index in range(num_times))
    master_var_names = [var.VarName for var in master_vars]
    master_value_names = [
        name for name in master_var_names if name not in master_theta_names
    ]

    nm = gp.Model(env=env)
    nm.Params.OutputFlag = 0
    nm.Params.Threads = 2
    nm.Params.Seed = 0
    nm.Params.Method = -1

    t0 = time_values[0]
    nf = []
    for slot, element_id in enumerate(f_ids):
        nf.append(
            nm.addVar(
                lb=f_lb[0][slot],
                ub=f_ub[0][slot],
                obj=f_obj[0][slot],
                vtype="C",
                name=f"f{t0}[{element_id}]",
            )
        )
    no = []
    for slot, element_id in enumerate(o_ids):
        no.append(
            nm.addVar(
                lb=o_lb[0][slot],
                ub=o_ub[0][slot],
                obj=o_obj[0][slot],
                vtype="C",
                name=f"o{t0}[{element_id}]",
            )
        )
    nd = []
    for slot, element_id in enumerate(d_ids):
        nd.append(
            nm.addVar(
                lb=d_lb[0][slot],
                ub=d_ub[0][slot],
                obj=d_obj[0][slot],
                vtype="C",
                name=f"d{t0}[{element_id}]",
            )
        )

    row_objects = {"b": [], "v": [], "l": []}
    for kind in ("b", "v", "l"):
        code = kind_to_code[kind]
        for slot, row_id in enumerate(row_keys[kind]):
            terms = rows0[(code, row_id)]
            coeffs = []
            variables = []
            for family, element_id, coef in terms:
                if family == "f":
                    variables.append(nf[f_slot[element_id]])
                elif family == "o":
                    variables.append(no[o_slot[element_id]])
                elif family == "d":
                    variables.append(nd[d_slot[element_id]])
                else:
                    raise RuntimeError("Unexpected network row term")
                coeffs.append(coef)
            expr = gp.LinExpr(coeffs, variables) if coeffs else gp.LinExpr()
            row = nm.addLConstr(
                expr,
                sense_vals[kind][0][slot],
                rhs_vals[kind][0][slot],
                f"{kind}{t0}[{row_id}]",
            )
            row_objects[kind].append(row)
    nm.update()
    if nm.NumVars != num_f + num_o + num_d:
        raise RuntimeError("Hourly network variable count mismatch")
    if nm.NumConstrs != num_b + num_v + num_l:
        raise RuntimeError("Hourly network constraint count mismatch")

    def attr_varies(values_by_time):
        base = values_by_time[0]
        return any(row != base for row in values_by_time[1:])

    state = {
        "f_lb_varies": attr_varies(f_lb),
        "f_ub_varies": attr_varies(f_ub),
        "f_obj_varies": attr_varies(f_obj),
        "o_lb_varies": attr_varies(o_lb),
        "o_ub_varies": attr_varies(o_ub),
        "o_obj_varies": attr_varies(o_obj),
        "d_lb_varies": attr_varies(d_lb),
        "d_ub_varies": attr_varies(d_ub),
        "d_obj_varies": attr_varies(d_obj),
        "b_rhs_varies": attr_varies(rhs_vals["b"]),
        "v_rhs_varies": attr_varies(rhs_vals["v"]),
        "l_rhs_varies": attr_varies(rhs_vals["l"]),
        "b_sense_varies": attr_varies(sense_vals["b"]),
        "v_sense_varies": attr_varies(sense_vals["v"]),
        "l_sense_varies": attr_varies(sense_vals["l"]),
    }

    f_names = [[f"f{time_values[tp]}[{element}]" for element in f_ids] for tp in range(num_times)]
    o_names = [[f"o{time_values[tp]}[{element}]" for element in o_ids] for tp in range(num_times)]
    d_names = [[f"d{time_values[tp]}[{element}]" for element in d_ids] for tp in range(num_times)]

    context = {
        "m": m,
        "nm": nm,
        "base": base,
        "time_values": time_values,
        "gen_ids": gen_ids,
        "num_times": num_times,
        "num_gens": num_gens,
        "num_f": num_f,
        "num_o": num_o,
        "num_d": num_d,
        "p_var_objs": p_var_objs,
        "theta_list": theta_list,
        "master_vars": master_vars,
        "master_var_names": master_var_names,
        "master_theta_names": master_theta_names,
        "master_value_names": master_value_names,
        "pterms_hours": pterms_hours,
        "f_lb": f_lb,
        "f_ub": f_ub,
        "f_obj": f_obj,
        "o_lb": o_lb,
        "o_ub": o_ub,
        "o_obj": o_obj,
        "d_lb": d_lb,
        "d_ub": d_ub,
        "d_obj": d_obj,
        "rhs_vals": rhs_vals,
        "sense_vals": sense_vals,
        "row_objects": row_objects,
        "nf": nf,
        "no": no,
        "nd": nd,
        "f_names": f_names,
        "o_names": o_names,
        "d_names": d_names,
        "state": state,
        "num_b": num_b,
        "num_v": num_v,
        "num_l": num_l,
    }
    return context


def _solve_network_hour(ctx, time_pos, p_values, remaining_time):
    nm = ctx["nm"]
    nf = ctx["nf"]
    no = ctx["no"]
    nd = ctx["nd"]
    state = ctx["state"]
    row_objects = ctx["row_objects"]

    if state["f_lb_varies"]:
        nm.setAttr("LB", nf, ctx["f_lb"][time_pos])
    if state["f_ub_varies"]:
        nm.setAttr("UB", nf, ctx["f_ub"][time_pos])
    if state["f_obj_varies"]:
        nm.setAttr("Obj", nf, ctx["f_obj"][time_pos])
    if state["o_lb_varies"]:
        nm.setAttr("LB", no, ctx["o_lb"][time_pos])
    if state["o_ub_varies"]:
        nm.setAttr("UB", no, ctx["o_ub"][time_pos])
    if state["o_obj_varies"]:
        nm.setAttr("Obj", no, ctx["o_obj"][time_pos])
    if state["d_lb_varies"]:
        nm.setAttr("LB", nd, ctx["d_lb"][time_pos])
    if state["d_ub_varies"]:
        nm.setAttr("UB", nd, ctx["d_ub"][time_pos])
    if state["d_obj_varies"]:
        nm.setAttr("Obj", nd, ctx["d_obj"][time_pos])

    rhs_b = list(ctx["rhs_vals"]["b"][time_pos])
    pterms = ctx["pterms_hours"][time_pos]
    for bus_slot, terms in enumerate(pterms):
        value = rhs_b[bus_slot]
        for gen_pos, coef in terms:
            value -= coef * p_values[gen_pos]
        rhs_b[bus_slot] = value
    nm.setAttr("RHS", row_objects["b"], rhs_b)
    if state["v_rhs_varies"]:
        nm.setAttr("RHS", row_objects["v"], ctx["rhs_vals"]["v"][time_pos])
    if state["l_rhs_varies"]:
        nm.setAttr("RHS", row_objects["l"], ctx["rhs_vals"]["l"][time_pos])
    if state["b_sense_varies"]:
        nm.setAttr("Sense", row_objects["b"], ctx["sense_vals"]["b"][time_pos])
    if state["v_sense_varies"]:
        nm.setAttr("Sense", row_objects["v"], ctx["sense_vals"]["v"][time_pos])
    if state["l_sense_varies"]:
        nm.setAttr("Sense", row_objects["l"], ctx["sense_vals"]["l"][time_pos])
    nm.update()

    nm.Params.TimeLimit = max(0.5, remaining_time)
    nm.optimize()
    if nm.Status != gp.GRB.OPTIMAL or nm.SolCount < 1:
        nm.reset(1)
        nm.optimize()
    if nm.Status != gp.GRB.OPTIMAL or nm.SolCount < 1:
        nm.Params.Presolve = 0
        nm.Params.Method = 1
        nm.optimize()
        nm.Params.Presolve = -1
        nm.Params.Method = -1
    if nm.Status != gp.GRB.OPTIMAL or nm.SolCount < 1:
        nm.reset(1)
        nm.Params.FeasibilityTol = 1e-4
        nm.Params.Presolve = 0
        nm.Params.Method = 1
        nm.optimize()
        nm.Params.FeasibilityTol = 1e-6
        nm.Params.Presolve = -1
        nm.Params.Method = -1
    if nm.Status != gp.GRB.OPTIMAL or nm.SolCount < 1:
        return None

    objective = nm.ObjVal
    pi = nm.getAttr("Pi", row_objects["b"])
    slopes = [0.0] * ctx["num_gens"]
    for bus_slot, terms in enumerate(pterms):
        dual = pi[bus_slot]
        for gen_pos, coef in terms:
            slopes[gen_pos] += -coef * dual
    return objective, slopes


def _capture_network_solution(ctx):
    nm = ctx["nm"]
    nf = ctx["nf"]
    no = ctx["no"]
    nd = ctx["nd"]
    f_vals = nm.getAttr("X", nf)
    o_vals = nm.getAttr("X", no)
    d_vals = nm.getAttr("X", nd)
    return f_vals, o_vals, d_vals


def _clamp_value(value, low, high):
    if not math.isfinite(value):
        return None
    if value < low:
        if low - value > 1e-6:
            return None
        value = low
    elif value > high:
        if value - high > 1e-6:
            return None
        value = high
    return value


def _build_combined_solution(ctx, master_values, network_values):
    solution = {}
    base = ctx["base"]
    vindex = base["vindex"]
    vlb = base["vlb"]
    vub = base["vub"]
    vtype = base["vtype"]
    for name in ctx["master_value_names"]:
        value = master_values.get(name, 0.0)
        if not math.isfinite(value):
            value = 0.0
        original_index = vindex[name]
        low = vlb[original_index]
        high = vub[original_index]
        value = _clamp_value(value, low, high)
        if value is None:
            value = min(max(master_values.get(name, 0.0), low), high)
        if vtype[original_index] in ("B", "I"):
            value = float(round(value))
        if abs(value) > 1e-13:
            solution[name] = value
    for time_pos in range(ctx["num_times"]):
        f_vals, o_vals, d_vals = network_values[time_pos]
        for slot, value in enumerate(f_vals):
            raw_value = value
            value = _clamp_value(
                value, ctx["f_lb"][time_pos][slot], ctx["f_ub"][time_pos][slot]
            )
            if value is None:
                value = min(
                    max(raw_value, ctx["f_lb"][time_pos][slot]),
                    ctx["f_ub"][time_pos][slot],
                )
            if value is not None and abs(value) > 1e-13:
                solution[ctx["f_names"][time_pos][slot]] = value
        for slot, value in enumerate(o_vals):
            raw_value = value
            value = _clamp_value(
                value, ctx["o_lb"][time_pos][slot], ctx["o_ub"][time_pos][slot]
            )
            if value is None:
                value = min(
                    max(raw_value, ctx["o_lb"][time_pos][slot]),
                    ctx["o_ub"][time_pos][slot],
                )
            if value is not None and abs(value) > 1e-13:
                solution[ctx["o_names"][time_pos][slot]] = value
        for slot, value in enumerate(d_vals):
            raw_value = value
            value = _clamp_value(
                value, ctx["d_lb"][time_pos][slot], ctx["d_ub"][time_pos][slot]
            )
            if value is None:
                value = min(
                    max(raw_value, ctx["d_lb"][time_pos][slot]),
                    ctx["d_ub"][time_pos][slot],
                )
            if value is not None and abs(value) > 1e-13:
                solution[ctx["d_names"][time_pos][slot]] = value
    return solution


def _extract_model_solution(m, base):
    vindex = base["vindex"]
    vlb = base["vlb"]
    vub = base["vub"]
    vtype = base["vtype"]
    values = {}
    invalid = 0
    for var in m.getVars():
        name = var.VarName
        value = var.X
        if not math.isfinite(value):
            invalid += 1
            value = 0.0
        original_index = vindex[name]
        low = vlb[original_index]
        high = vub[original_index]
        cleaned = _clamp_value(value, low, high)
        if cleaned is None:
            invalid += 1
            cleaned = min(max(value, low), high) if math.isfinite(value) else 0.0
        if vtype[original_index] in ("B", "I"):
            rounded = float(round(cleaned))
            if abs(cleaned - rounded) > 1e-6:
                invalid += 1
            cleaned = rounded
        if abs(cleaned) > 1e-13:
            values[name] = cleaned
    return values, invalid


def _refine_with_full_lp(env, model_path, ctx, best_master_values, output_path, deadline):
    if _remaining(deadline) < 25.0:
        return None
    mf = gp.read(model_path, env=env)
    mf.Params.OutputFlag = 0
    mf.Params.Threads = 2
    mf.Params.Seed = 0
    base = ctx["base"]
    vtype = base["vtype"]
    vindex = base["vindex"]
    vnames = base["vnames"]
    for var in mf.getVars():
        index = vindex[var.VarName]
        if vtype[index] in ("B", "I"):
            raw = best_master_values.get(var.VarName, 0.0)
            if vtype[index] == "B":
                value = 1.0 if raw > 0.5 else 0.0
            else:
                value = float(round(raw))
            var.LB = value
            var.UB = value
    remaining = _remaining(deadline)
    if remaining <= 2.0:
        mf.dispose()
        return None
    mf.Params.TimeLimit = max(0.5, remaining - 5.0)
    mf.Params.FeasibilityTol = 1e-8
    mf.optimize()
    if mf.SolCount < 1 and _remaining(deadline) > 12.0:
        mf.Params.FeasibilityTol = 1e-7
        mf.Params.TimeLimit = max(0.5, _remaining(deadline) - 5.0)
        mf.optimize()
    if mf.SolCount < 1 and _remaining(deadline) > 12.0:
        mf.Params.FeasibilityTol = 1e-6
        mf.Params.TimeLimit = max(0.5, _remaining(deadline) - 5.0)
        mf.optimize()
    _log(f"refined status={mf.Status} sols={mf.SolCount} obj={mf.ObjVal if mf.SolCount else None}")
    if mf.SolCount < 1:
        mf.dispose()
        return None
    values, invalid = _extract_model_solution(mf, base)
    objective = mf.ObjVal
    mf.dispose()
    if invalid:
        _log(f"final solution invalid count={invalid}")
    _atomic_write(output_path, values)
    return objective


def _quick_repair(ctx, best_master_values, deadline):
    m = ctx["m"]
    nm = ctx["nm"]
    base = ctx["base"]
    vindex = base["vindex"]
    vtype = base["vtype"]
    for var in m.getVars():
        if var.VarName in ctx["master_theta_names"]:
            continue
        original_type = vtype[vindex[var.VarName]]
        if original_type in ("B", "I"):
            raw = best_master_values.get(var.VarName, 0.0)
            if not math.isfinite(raw):
                raw = 0.0
            if original_type == "B":
                value = 1.0 if raw > 0.5 else 0.0
            else:
                value = float(round(raw))
            var.LB = value
            var.UB = value
    remaining = _remaining(deadline)
    if remaining <= 20.0:
        return None
    m.Params.MIPGap = 0.0
    m.Params.TimeLimit = max(1.0, min(30.0, remaining - 15.0))
    m.optimize()
    _log(f"quick master status={m.Status} sols={m.SolCount} obj={m.ObjVal if m.SolCount else None}")
    if m.SolCount < 1:
        return None
    nm.Params.Method = 2
    nm.Params.FeasibilityTol = 1e-9
    nm.Params.OptimalityTol = 1e-9
    p_vars = ctx["p_var_objs"]
    p_values = [
        [p_vars[time_pos][gen_pos].X for gen_pos in range(ctx["num_gens"])]
        for time_pos in range(ctx["num_times"])
    ]
    network_values = []
    network_objective = 0.0
    for time_pos in range(ctx["num_times"]):
        if _remaining(deadline) < 18.0:
            return None
        hour_remaining = max(0.5, min(20.0, _remaining(deadline) - 15.0))
        nm.Params.Method = 2
        nm.Params.FeasibilityTol = 1e-9
        nm.Params.OptimalityTol = 1e-9
        result = _solve_network_hour(
            ctx, time_pos, p_values[time_pos], hour_remaining
        )
        if result is None:
            _log(f"quick network failed hour={time_pos} status={ctx['nm'].Status}")
            return None
        network_objective += result[0]
        network_values.append(_capture_network_solution(ctx))
    master_values = {var.VarName: var.X for var in m.getVars()}
    solution = _build_combined_solution(ctx, master_values, network_values)
    theta_sum = sum(var.X for var in ctx["theta_list"])
    unit_objective = m.ObjVal - theta_sum
    return solution, unit_objective + network_objective


def _fallback_direct(env, model_path, output_path, deadline):
    remaining = _remaining(deadline)
    if remaining <= 1.0:
        return False
    mf = gp.read(model_path, env=env)
    mf.Params.OutputFlag = 0
    mf.Params.Threads = 2
    mf.Params.Seed = 0
    mf.Params.TimeLimit = max(0.5, remaining - 2.0)
    mf.Params.MIPGap = 0.01
    mf.Params.MIPFocus = 1
    mf.optimize()
    if mf.SolCount < 1:
        mf.dispose()
        return False
    base = _collect_gurobi_structure(mf)
    values, _ = _extract_model_solution(mf, base)
    mf.dispose()
    _atomic_write(output_path, values)
    return True


def _run_benders(env, model_path, output_path, deadline):
    context = _prepare_benders(env, model_path, deadline)
    m = context["m"]
    nm = context["nm"]
    num_times = context["num_times"]
    num_gens = context["num_gens"]
    p_vars = context["p_var_objs"]
    theta_vars = context["theta_list"]
    master_vars = context["master_vars"]
    master_var_names = context["master_var_names"]
    master_theta_names = context["master_theta_names"]

    m.Params.OutputFlag = 0
    if os.environ.get("SCUC_VERBOSE_MASTER"):
        m.Params.OutputFlag = 1
    m.Params.Threads = 2
    m.Params.Seed = 0
    m.Params.MIPFocus = int(os.environ.get("SCUC_INIT_FOCUS", "0"))
    m.Params.FeasibilityTol = 1e-8

    best_ub = float("inf")
    best_master_values = None
    best_network_values = None
    best_network_objectives = None
    best_p = None
    previous_p = None
    tight_mode = False
    previous_subgap = None
    cut_params = [[] for _ in range(num_times)]
    benders_end = deadline - min(300.0, max(90.0, _remaining(deadline) * 0.25))

    for iteration in range(1, 13):
        remaining_benders = benders_end - time.monotonic()
        if remaining_benders <= 8.0:
            break
        if best_master_values is not None and best_network_objectives is not None:
            start_theta = []
            for time_pos in range(num_times):
                required = best_network_objectives[time_pos]
                if best_p is not None:
                    for intercept, slopes in cut_params[time_pos]:
                        value = intercept + sum(
                            slopes[gen_pos] * best_p[time_pos][gen_pos]
                            for gen_pos in range(num_gens)
                        )
                        if value > required:
                            required = value
                start_theta.append(max(0.0, required) + 0.01)
            start_values = []
            for name in master_var_names:
                if name in master_theta_names:
                    time_pos = int(name[name.index("[") + 1 : -1])
                    start_values.append(start_theta[time_pos])
                else:
                    start_values.append(best_master_values.get(name, 0.0))
            m.setAttr("Start", master_vars, start_values)
            m.update()
        if iteration <= 2:
            m.Params.MIPFocus = int(os.environ.get("SCUC_INIT_FOCUS", "0"))
            m.Params.MIPGap = 0.0005
            master_limit = min(45.0, remaining_benders - 4.0)
        elif tight_mode:
            m.Params.MIPFocus = int(os.environ.get("SCUC_TIGHT_FOCUS", "0"))
            m.Params.MIPGap = 0.0
            master_limit = min(750.0, remaining_benders - 4.0)
        elif previous_subgap is not None and previous_subgap <= max(
            1e-3, 1e-8 * max(1.0, abs(best_ub))
        ):
            tight_mode = True
            m.Params.MIPFocus = int(os.environ.get("SCUC_TIGHT_FOCUS", "0"))
            m.Params.MIPGap = 0.0
            master_limit = min(750.0, remaining_benders - 4.0)
        elif iteration == 3:
            m.Params.MIPFocus = int(os.environ.get("SCUC_INIT_FOCUS", "0"))
            m.Params.MIPGap = 0.00002
            master_limit = min(180.0, remaining_benders - 4.0)
        elif previous_subgap is not None and previous_subgap > max(
            10.0, 1e-7 * max(1.0, abs(best_ub))
        ):
            m.Params.MIPFocus = int(os.environ.get("SCUC_INIT_FOCUS", "0"))
            m.Params.MIPGap = 0.00001
            master_limit = min(150.0, remaining_benders - 4.0)
        else:
            m.Params.MIPFocus = int(os.environ.get("SCUC_INIT_FOCUS", "0"))
            m.Params.MIPGap = 0.000005
            master_limit = min(300.0, remaining_benders - 4.0)
        m.Params.TimeLimit = max(4.0, master_limit)
        _log(
            f"master iter={iteration} gap={m.Params.MIPGap} limit={m.Params.TimeLimit:.1f} rem={remaining_benders:.1f}"
        )
        started = time.monotonic()
        m.optimize()
        master_time = time.monotonic() - started
        if m.SolCount < 1:
            _log(f"master no solution status={m.Status}")
            break
        master_bound = m.ObjBound
        master_objective = m.ObjVal
        theta_values = m.getAttr("X", theta_vars)
        theta_sum = sum(theta_values)
        unit_objective = master_objective - theta_sum
        p_values = [
            [p_vars[time_pos][gen_pos].X for gen_pos in range(num_gens)]
            for time_pos in range(num_times)
        ]

        network_objectives = []
        all_cuts = []
        network_solutions = []
        failed = False
        for time_pos in range(num_times):
            remaining = max(
                0.5, min(10.0, benders_end - time.monotonic() - 2.0)
            )
            result = _solve_network_hour(
                context, time_pos, p_values[time_pos], remaining
            )
            if result is None:
                hour_load = -sum(context["rhs_vals"]["b"][time_pos])
                hour_sum = sum(p_values[time_pos])
                _log(
                    f"network subproblem failed hour={time_pos} status={nm.Status} psum={hour_sum:.6f} load={hour_load:.6f} diff={hour_sum - hour_load:.6f}"
                )
                failed = True
                break
            objective, slopes = result
            network_objectives.append(objective)
            dot = sum(
                slopes[gen_pos] * p_values[time_pos][gen_pos]
                for gen_pos in range(num_gens)
            )
            intercept = objective - dot
            all_cuts.append((time_pos, intercept, slopes))
            network_solutions.append(_capture_network_solution(context))
        if failed:
            break

        network_objective = sum(network_objectives)
        candidate_ub = unit_objective + network_objective
        incumbent_benders_gap = network_objective - theta_sum
        if candidate_ub < best_ub:
            best_ub = candidate_ub
            best_master_values = {}
            master_x = m.getAttr("X", master_vars)
            for index, name in enumerate(master_var_names):
                if name not in master_theta_names:
                    best_master_values[name] = master_x[index]
            best_network_values = network_solutions
            best_network_objectives = list(network_objectives)
            best_p = p_values
            backup = _build_combined_solution(
                context, best_master_values, best_network_values
            )
            _atomic_write(output_path, backup)
            _log(
                f"new best iter={iteration} ub={best_ub:.2f} unit={unit_objective:.2f} net={network_objective:.2f} bound={master_bound:.2f} benders_gap={incumbent_benders_gap:.4g}"
            )
        else:
            _log(
                f"iter={iteration} ub={candidate_ub:.2f} best={best_ub:.2f} net={network_objective:.2f} bound={master_bound:.2f} benders_gap={incumbent_benders_gap:.4g}"
            )
        _log(f"master status={m.Status} nodes={m.NodeCount:.1f} time={master_time:.2f}")

        global_gap = (best_ub - master_bound) / max(1.0, abs(best_ub))
        previous_subgap = incumbent_benders_gap
        if global_gap <= 1e-5:
            break
        if tight_mode and incumbent_benders_gap <= max(
            1e-3, 1e-8 * max(1.0, abs(unit_objective))
        ):
            break
        if incumbent_benders_gap <= max(1e-3, 1e-8 * max(1.0, abs(unit_objective))):
            changed = True
            if previous_p is not None:
                max_delta = 0.0
                for time_pos in range(num_times):
                    for gen_pos in range(num_gens):
                        delta = abs(p_values[time_pos][gen_pos] - previous_p[time_pos][gen_pos])
                        if delta > max_delta:
                            max_delta = delta
                changed = max_delta > 1e-5
            if not changed:
                if m.Status == gp.GRB.OPTIMAL and m.Params.MIPGap <= 1e-5:
                    break
                if tight_mode:
                    break
                tight_mode = True
                previous_p = p_values
                continue
        else:
            tight_mode = False
        previous_p = p_values
        for time_pos, intercept, slopes in all_cuts:
            cut_params[time_pos].append((intercept, slopes))
            expr = theta_vars[time_pos] - gp.quicksum(
                slopes[gen_pos] * p_vars[time_pos][gen_pos]
                for gen_pos in range(num_gens)
                if abs(slopes[gen_pos]) > 1e-12
            )
            m.addConstr(expr >= intercept, name=f"BCUT_{iteration}_{time_pos}")
        m.update()

    if best_master_values is None:
        m.dispose()
        nm.dispose()
        raise RuntimeError("Benders produced no feasible candidate")

    backup = _build_combined_solution(
        context, best_master_values, best_network_values
    )
    _atomic_write(output_path, backup)
    if os.environ.get("SCUC_SAVE_BACKUP"):
        _atomic_write(str(output_path) + ".backup", backup)

    quick = _quick_repair(context, best_master_values, deadline)
    if quick is not None:
        quick_solution, quick_objective = quick
        _atomic_write(output_path, quick_solution)
        _log(f"quick repair objective={quick_objective:.2f}")

    m.dispose()
    nm.dispose()
    for key in ("m", "nm"):
        context.pop(key, None)
    for key in ("vlist", "clist", "cnames"):
        context["base"].pop(key, None)
    _log(f"starting full LP refinement best_ub={best_ub:.2f}")
    refined_objective = _refine_with_full_lp(
        env,
        model_path,
        context,
        best_master_values,
        output_path,
        deadline,
    )
    _log(f"finished refinement obj={refined_objective}")
    return True


def main(model_path, output_path):
    deadline = float(os.environ.get("MEB_CASE_DEADLINE", time.monotonic() + 1200.0))
    with gp.Env(empty=True) as env:
        env.setParam("OutputFlag", 0)
        env.setParam("ThreadLimit", 2)
        env.start()
        try:
            _run_benders(env, model_path, output_path, deadline)
            return 0
        except Exception as exc:
            _log(f"Benders failed: {exc!r}")
        try:
            if _fallback_direct(env, model_path, output_path, deadline):
                return 0
        except Exception as exc:
            _log(f"Fallback failed: {exc!r}")
    return 1


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1], sys.argv[2]))
