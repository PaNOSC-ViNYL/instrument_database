def add_2d_monitor(
    calculator,
    name,
    AT,
    RELATIVE,
    width=0.1,
    height=0.1,
    x_bins=200,
    y_bins=200,
):
    monitor = calculator.add_component(
        name,
        "Monitor_nD",
        AT=AT,
        RELATIVE=RELATIVE,
    )

    monitor.set_parameters(
        xwidth=width,
        yheight=height,
        filename=f'"{name}.dat"',
        restore_neutron=1,
        options=f'"x limits={-width/2},{width/2} bins={x_bins} '
                f'y limits={-height/2},{height/2} bins={y_bins}"',
    )

    return monitor

def add_spherical_monitor(
    calculator,
    name,
    AT,
    RELATIVE,
    radius=0.1,
    theta_bins=180,
    phi_bins=90,
):

    monitor = calculator.add_component(
        name,
        "Monitor_nD",
        AT=AT,
        RELATIVE=RELATIVE,
    )

    monitor.set_parameters(
        radius=radius,
        filename=f'"{name}.dat"',
        restore_neutron=1,
        options=f'"sphere theta limits=-180,180 bins={theta_bins} phi limits=-90,90 bins={phi_bins}"',
    )

    return monitor
