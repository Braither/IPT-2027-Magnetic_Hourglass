"""Casos mínimos de fronteras, interpolación, retornos y anomalías."""
import tempfile
import gzip
import unittest
from pathlib import Path

from detectar_cruces import detect


class DetectorTest(unittest.TestCase):
    def test_cruces_y_ids(self):
        samples = [
            (0, [(1, 0, .0001), (2, .003, .0001)]),
            (50, [(1, .0001, -.0001), (2, .003, -.0001)]),
            (100, [(1, .0001, .0001)]),
            (150, [(1, .0001, -.0001)]),
            (200, []),
        ]
        with tempfile.TemporaryDirectory() as temp:
            path = Path(temp)/'test.dump'
            with path.open('w') as out:
                for step, atoms in samples:
                    out.write(f'ITEM: TIMESTEP\n{step}\nITEM: NUMBER OF ATOMS\n{len(atoms)}\nITEM: BOX BOUNDS ff ff pp\n-1 1\n-1 1\n-1 1\nITEM: ATOMS id x y vx vy\n')
                    for ident, x, y in atoms:
                        out.write(f'{ident} {x} {y} 0 -1\n')
            events, meta = detect(path, 0, 50)
            compressed = Path(temp)/'test.dump.gz'
            with gzip.open(compressed, 'wt') as out:
                out.write(path.read_text())
            zipped_events, _ = detect(compressed, 0, 50)
            self.assertEqual(events, zipped_events)
        self.assertEqual(len(events), 4)
        self.assertAlmostEqual(events[0]['time_s'], 5e-6)
        self.assertEqual([e['direction'] for e in events], ['descendente','descendente','ascendente','descendente'])
        self.assertEqual([e['first_crossing'] for e in events], [True, False, False, False])
        self.assertFalse(events[1]['in_opening'])
        self.assertEqual(meta['saltos_de_frames'], 0)


if __name__ == '__main__':
    unittest.main()
