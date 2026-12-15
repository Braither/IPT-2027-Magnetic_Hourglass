"""Render the existing mixture input with the active campaign profiles."""


def change(source, old, new):
    if source.count(old) != 1:
        raise ValueError(f"Expected a single occurrence of {old!r} in the base input")
    return source.replace(old, new, 1)


def render_input(source, row, physical, instrument, output, observation):
    kind = row["field_type"]
    style = {"spatial": "magnetic/dipole/spatial",
             "periodic": "magnetic/dipole/mix/time"}.get(kind, "magnetic/dipole/mix")
    source = source.replace("magnetic/dipole/mix", style)
    source = change(source, "variable rho equal 7870.0", f'variable rho equal {physical["density_kg_m3"]}')
    source = change(source, "variable grav equal 9.81", f'variable grav equal {physical["gravity_m_s2"]}')
    if physical["semiangle_deg"] != 30:
        source = source.replace("PI/6", f'{physical["semiangle_deg"]}*PI/180.0')
    bounds = " ".join(str(n) for axis in ("x", "y", "z") for n in physical[f"box_{axis}_m"])
    source = change(source, "region box block -0.041 0.041 -0.100 0.030 -0.0005 0.0005 units box",
                    f"region box block {bounds} units box")
    xmin, xmax = physical["box_x_m"]
    zmin, zmax = physical["box_z_m"]
    source = change(source, "region volumen block -0.041 0.041 ${fill_ymin} ${fill_ymax} -0.0005 0.0005",
                    f"region volumen block {xmin} {xmax} ${{fill_ymin}} ${{fill_ymax}} {zmin} {zmax}")
    source = change(source, "neighbor 0.0001 bin", f'neighbor {physical["neighbor_skin_m"]} bin')
    source = source.replace("1.02*v_d", f'{physical["fill_min_spacing_d"]}*v_d')
    source = source.replace("maxtry 200000", f'maxtry {physical["fill_extra_maxtry"]}')
    source = source.replace("maxtry 2000", f'maxtry {physical["fill_primary_maxtry"]}', 1)
    if physical.get("prepared_placements"):
        lines = source.splitlines()
        start = next(i for i, line in enumerate(lines) if line.startswith("create_atoms 1 random "))
        stop = next(i for i, line in enumerate(lines) if 'INSERTION_INCOMPLETE' in line)
        lines[start:stop] = ["include ${out}/estados/placement.in"]
        source = "\n".join(lines) + "\n"
    source = change(source, 'hertz/material ${E} 0.5 0.3 tangential mindlin NULL 1.0 0.5 damping tsuji',
                    'hertz/material ${E} '+f'{physical["restitution"]} {physical["poisson"]} '
                    f'tangential mindlin NULL 1.0 {physical["friction"]} damping tsuji')
    if kind == "spatial":
        source = change(source, "${Bo_m} ${theta_rad} ${r_cut}", "${Bo_m} ${G} ${r_cut}")
    source = change(source, "round(0.0005/v_dt)", "round(v_global_period/v_dt)")
    source = change(source, "round(0.036/v_dt)", "round(v_settle_window/v_dt)")
    source = change(source, "round(0.005/v_dt)", "round(v_flow_block/v_dt)")
    source = change(source, "v_kstar nmax 73", "v_kstar nmax ${settle_samples}")
    source = change(source, "variable ib loop 25", 'variable ib loop ${settle_windows}')
    source = change(source, '"${kmax} < 1.0e-4"', '"${kmax} < ${settle_max_Kstar}"')
    source = change(source, "v_above<20", "v_above<v_exhaustion")
    if "upper_escape_y_m" in observation:
        source = change(source, 'if "${endcheck} > 0"',
                        'if "$(c_ymax >= v_upper_escape_y)" then "variable motivo internal 3" "jump SELF finished"\n'
                        'if "${endcheck} > 0"')
    source = change(source, "INF -0.040 INF INF units box", "INF ${collector_y} INF INF units box")
    width = instrument["crossing_halfwidth_d"]
    source = change(source, "$(-2*v_d) $(2*v_d)", f"$(-{width}*v_d) $({width}*v_d)")
    # Observe pauses and possible resumptions through the shared horizon.
    source = "\n".join(line for line in source.splitlines()
                       if not line.startswith(("fix nhist ", "variable range_n ", "variable jamcheck ",
                                               "variable jam_min ", "variable jam_after ", "# Candidate requires ",
                                               'if "${jamcheck} == 1"'))) + "\n"
    if not output["global_dump"]:
        source = "\n".join(line for line in source.splitlines()
                           if not line.startswith(("dump traj ", "dump_modify traj "))) + "\n"
    else:
        source = change(source, "dump traj grains custom ", "dump traj grains custom/gz ")
        source = change(source, "${out}/dumps/granos.dump ", "${out}/dumps/granos.dump.gz ")
    activate = f"pair_coeff * * {style} activate"
    if kind == "periodic":
        source = change(source, activate,
                        f"pair_coeff * * {style} periodic ${{frequency}} ${{phase}} ${{t0}}\n"+activate)
        bo_expression = "${Bo_m}*cos(2*PI*v_frequency*v_elapsed+v_phase)^2"
    else:
        bo_expression = "${Bo_m}"
    if kind in ("force_only", "uniform_force"):
        source = change(source, "group grains type 1 2", "group grains type 1 2\ngroup magnetizable type 1")
        source = change(source, activate, activate+"""
variable f_external equal -v_b_grad*v_massgrain*v_grav
variable U_external atom v_b_grad*mass*v_grav*y
fix fexternal magnetizable addforce 0.0 v_f_external 0.0 energy v_U_external
fix_modify fexternal energy yes""")
    field = f"""
variable fieldstep equal round(v_field_period/v_dt)
variable bo_applied equal {bo_expression}
fix fieldlog all print ${{fieldstep}} "${{elapsed}} ${{bo_applied}} ${{G}} ${{b_grad}}" file ${{out}}/datos/campo.dat screen no title "# t_s imposed_Bo_or_Bo_at_origin G_T_m b_grad"
"""
    source = change(source, "region medicion block", field+"region medicion block")
    return source


def plugin_key(row):
    return {"spatial": "spatial_plugin", "periodic": "time_plugin"}.get(row["field_type"], "mix_plugin")
