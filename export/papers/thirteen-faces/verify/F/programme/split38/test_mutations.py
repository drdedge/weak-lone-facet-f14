"""Malformed coverage and regression checks. No stream on disk is changed."""
from pathlib import Path
from unittest.mock import patch
import runpy

here = Path(__file__).parent
v = runpy.run_path(str(here / 'verify.py'))
w = runpy.run_path(str(here / 'verify_extensions.py'))
check = v['check']


def reject(probe):
    try:
        probe()
    except ArithmeticError:
        return
    raise ArithmeticError('mutation accepted')


def damaged(reader, content):
    with patch.object(Path, 'read_text', return_value=content):
        reject(reader)


def main():
    for reader in (lambda: v['replay'](3), lambda: w['replay'](3, 9)):
        for data in ('[]', '[-1]', '[true]', '[1.0]', '[0]', '[[1,2]]', '[[1,0,1]]'):
            damaged(reader, data)
    reject(lambda: v['split'](((0,1),), (1,)))
    reject(lambda: v['multiple'](8000, 6))
    reject(lambda: w['replay'](3, 10))
    print('14 malformed streams rejected, unsplittable and angle guards and attachment guard passed')

    # Both directions touching a split must still be checked.
    rect = ((10, 19), (0, 7))
    left, right = v['split'](rect,(1,1))
    check(left == ((10,14),(0,7)) and right == ((14,19),(0,7)))
    print('closed integer split retained')

    hard = v['long_prepare'](3,(12500,12500,73600000,73600001),True)
    check(hard and not v['long_pass'](hard) and v['conditional'](hard))
    print('conditional cap needed at crossing three sample')

    # Large left-side short transverse projection; arbitrary azimuth permitted.
    P = v['P']
    check(not v['short'](((10240,10240),(512,512),(P,P)), 10**30))
    print('impossible short target rejected')


if __name__=='__main__':
    main()
