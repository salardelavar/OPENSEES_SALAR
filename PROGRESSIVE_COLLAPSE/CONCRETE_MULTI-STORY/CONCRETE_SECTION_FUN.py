def CONFINED_CONCRETE_SECTION(secTag, h, b, cover, As, n_top, n_bot, n_mid_rows,
                              coreTag, coverTag, steelTag,
                              ny_core=14, nz_core=3, ny_cover=3, nz_cover=3):
    """
    Fiber section (units: mm, N). Local y = bending direction (depth h), local z = width b.
      n_top / n_bot : number of bars in the top / bottom layer   (each of area As)
      n_mid_rows    : number of intermediate rows, 2 bars per row (side bars), evenly spaced
    Core = confined concrete, cover = unconfined concrete.
    """
    import openseespy.opensees as ops
    y1, z1 = h / 2.0, b / 2.0
    yc, zc = y1 - cover, z1 - cover          # bar-centre lines

    ops.section('Fiber', secTag)
    # confined core
    ops.patch('rect', coreTag, ny_core, nz_core, -yc, -zc, yc, zc)
    # cover: top, bottom, left, right strips
    ops.patch('rect', coverTag, ny_cover, nz_core,  yc, -zc,  y1,  zc)   # top
    ops.patch('rect', coverTag, ny_cover, nz_core, -y1, -zc, -yc,  zc)   # bottom
    ops.patch('rect', coverTag, ny_core + 2 * ny_cover, nz_cover, -y1,  zc,  y1,  z1)   # +z side
    ops.patch('rect', coverTag, ny_core + 2 * ny_cover, nz_cover, -y1, -z1,  y1, -zc)   # -z side

    # reinforcement
    ops.layer('straight', steelTag, n_top, As,  yc,  zc,  yc, -zc)
    ops.layer('straight', steelTag, n_bot, As, -yc,  zc, -yc, -zc)
    for r in range(1, n_mid_rows + 1):
        y = -yc + 2.0 * yc * r / (n_mid_rows + 1)
        ops.layer('straight', steelTag, 2, As, y, zc, y, -zc)
