"""Low-temperature walls of dual face spins, indexed by primal bonds."""


def domains(rows, columns, torus):
    """Enumerate dual spin assignments and return edge sets in each sector."""
    height = rows if torus else rows - 1
    width = columns if torus else columns - 1
    face_count = height * width

    def face(r, c):
        # A face is indexed by its top-left corner. Every absent face of the
        # rectangle belongs to a single fixed exterior, with spin bit zero.
        if torus:
            return (r % height) * width + c % width
        if 0 <= r < height and 0 <= c < width:
            return r * width + c
        return face_count

    crossings = []
    row_twist = col_twist = 0
    for r in range(rows):
        for c in range(columns):
            east = 1 << (2 * (r * columns + c))
            if c < width:
                crossings.append((face(r - 1, c), face(r, c), east))
                if r == 0:
                    row_twist |= east
            if r < height:
                crossings.append((face(r, c - 1), face(r, c), east << 1))
                if c == 0:
                    col_twist |= east << 1

    # On a torus pin one face to remove global reversal. Antiperiodic
    # couplings across a dual seam toggle all walls along a primal cycle.
    periodic = set()
    for assignment in range(1 << (face_count - int(torus))):
        walls = 0
        for a, b, edge in crossings:
            if ((assignment >> a) ^ (assignment >> b)) & 1:
                walls |= edge
        periodic.add(walls)

    result = {"00": periodic}
    if torus:
        result["10"] = {w ^ row_twist for w in periodic}
        result["01"] = {w ^ col_twist for w in periodic}
        result["11"] = {w ^ row_twist ^ col_twist for w in periodic}
    return result
