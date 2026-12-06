import matplotlib.pyplot as plt

def PLOT_2D_FRAME(deformed_scale=1.0, title='', save=None, label_nodes=False):
    """Undeformed (black) and deformed (red dashed) shape of the CURRENT domain (removed elements are not drawn)."""
    import openseespy.opensees as ops
    fig, ax = plt.subplots(figsize=(11, 7))
    coords = {n: ops.nodeCoord(n) for n in ops.getNodeTags()}
    first = True
    for e in ops.getEleTags():
        n1, n2 = ops.eleNodes(e)
        (x1, y1), (x2, y2) = coords[n1], coords[n2]
        ux1, uy1 = ops.nodeDisp(n1)[:2]; ux2, uy2 = ops.nodeDisp(n2)[:2]
        ax.plot([x1, x2], [y1, y2], 'k-', lw=1, label='Undeformed' if first else None)
        ax.plot([x1 + deformed_scale * ux1, x2 + deformed_scale * ux2],
                [y1 + deformed_scale * uy1, y2 + deformed_scale * uy2],
                'r--', lw=1.5, label=f'Deformed (x{deformed_scale:g})' if first else None)
        first = False
    if label_nodes:
        for n, (x, y) in coords.items():
            ax.text(x, y, str(n), color='blue', fontsize=8)
    ax.set_aspect('equal', 'datalim'); ax.grid(alpha=.3); ax.legend()
    ax.set_xlabel('X [mm]'); ax.set_ylabel('Y [mm]'); ax.set_title(title or 'Undeformed and deformed shape')
    if save: fig.savefig(save, dpi=130, bbox_inches='tight')
    return fig

def PLOT_CURVES(curves, xlabel, ylabel, title, save=None, figsize=(10, 6)):
    """curves = [(x, y, 'label', 'style'), ...]"""
    fig, ax = plt.subplots(figsize=figsize)
    for x, y, lab, sty in curves:
        ax.plot(x, y, sty, label=lab, lw=2)
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel); ax.set_title(title); ax.grid(alpha=.3)
    if len(curves) > 1 or curves[0][2]: ax.legend()
    if save: fig.savefig(save, dpi=130, bbox_inches='tight')
    return fig
