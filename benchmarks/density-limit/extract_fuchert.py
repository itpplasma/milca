"""Points of the radiative collapses in W7-X from the vector graphics of Figs. 2 and 3 of G. Fuchert et al.,
Nucl. Fusion 60, 036020 (2020), doi:10.1088/1741-4326/ab6d40, manuscript at
https://www.osti.gov/pages/servlets/purl/1650348

pdftocairo -svg -f 10 -l 10 1650348.pdf fig2.svg && pdftocairo -svg -f 11 -l 11 1650348.pdf fig3.svg
python3 -I extract_fuchert.py fig2.svg fig3.svg > w7x_collapses.csv

The ticks of both axes give the scale. Their positions scatter about a line by less than the printed reading error.
"""
import re
import sys

# Power at which the symbols of the legend stand
LEGEND = {'fig2': 0.401, 'fig3': 2.164}
TICKS = {'fig2': (range(7), range(7)), 'fig3': (range(7), range(0, 15, 2))}


def numbers(text):
    return [float(x) for x in re.findall(r'-?\d+\.?\d*(?:e-?\d+)?', text)]


def paths(svg):
    """Style and points on the page of every path"""
    for tag in re.findall(r'<path\b[^>]*>', svg):
        get = {k: v for k, v in re.findall(r'([\w-]+)="([^"]*)"', tag)}
        xy = numbers(get.get('d', ''))
        points = list(zip(xy[::2], xy[1::2]))
        if 'transform' in get:
            a, b, c, d, e, f = numbers(get['transform'])
            points = [(a*x + c*y + e, b*x + d*y + f) for x, y in points]
        yield get, points


def line(position, value):
    """Least squares value = a + b position and the largest error"""
    n = len(value)
    mp, mv = sum(position)/n, sum(value)/n
    b = sum((p - mp)*(v - mv) for p, v in zip(position, value))/sum((p - mp)**2 for p in position)
    return mv - b*mp, b, max(abs(mv + b*(p - mp) - v) for p, v in zip(position, value))


def scale(svg, figure):
    short = [p for get, p in paths(svg) if get.get('stroke-width') == '8.00001' and len(p) == 2]
    # Ticks of the lower axis are vertical, those of the left axis horizontal
    x = sorted({round(p[0][0], 3) for p in short if abs(p[0][0] - p[1][0]) < 1e-3})
    y = sorted({round(p[0][1], 3) for p in short if abs(p[0][1] - p[1][1]) < 1e-3}, reverse=True)
    power, density = TICKS[figure]
    assert len(x) == len(power) and len(y) == len(density), (figure, x, y)
    return line(x, power), line(y, density)


def main():
    print('figure,colour,power_MW,line_average_density_1e19_m-3')
    for figure, name in zip(TICKS, sys.argv[1:]):
        with open(name) as file:
            svg = file.read()
        (x0, x1, ex), (y0, y1, ey) = scale(svg, figure)
        print(f'# {figure}: reading error {ex:.3f} MW, {ey:.3f}e19 m^-3')
        for get, p in paths(svg):
            fill = get.get('fill', '')
            if not fill.startswith('rgb') or len(p) < 20 or len(p) > 30:
                continue
            x = (min(q[0] for q in p) + max(q[0] for q in p))/2
            y = (min(q[1] for q in p) + max(q[1] for q in p))/2
            if abs(x0 + x1*x - LEGEND[figure]) < 1e-3:
                continue
            colour = '/'.join(f'{v:.0f}' for v in numbers(fill))
            print(f'{figure},{colour},{x0 + x1*x:.3f},{y0 + y1*y:.3f}')


if __name__ == '__main__':
    main()
