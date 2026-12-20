"""mktab48b: build the lib57 table cache once.  usage: mktab48b.py CACHE_DIR"""
import sys, os, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'lf57'))
import lib57      # noqa: E402
lib57.load_lflib(os.path.join(HERE, '..', 'lonefacet_reproof'))
t = time.time()
lib57.tables(sys.argv[1])
print('tables', time.time() - t)
