"""Independent synthetic and archival aggregate tests used by CI."""
import sys,unittest
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts/verify'))
from verify import check_invariance,check_volume,check_boundary,check_likelihood_results,check_integrity
class TestClockbreak(unittest.TestCase):
    def test_integrity(self):check_integrity()
    def test_missing_leaf(self):check_invariance()
    def test_temporal_volume(self):check_volume()
    def test_historical_aggregates(self):check_boundary()
    def test_numerical_regressions(self):check_likelihood_results()
if __name__=='__main__':unittest.main()
