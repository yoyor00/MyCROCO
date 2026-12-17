"""Tests for OCEAN/python/stage_scripts/change_loops_gpu.py.

Only the patterns the sources use today are pinned here.
"""

import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "OCEAN" / "python" / "stage_scripts" / "change_loops_gpu.py"


def change_loops(data, *options):
    """Run the script on the given bytes; return the bytes it writes."""
    with tempfile.TemporaryDirectory() as tmp:
        src = Path(tmp) / "in.f"
        dst = Path(tmp) / "out.f"
        src.write_bytes(data)
        subprocess.run([sys.executable, str(SCRIPT), *options,
                        "-i", str(src), "-o", str(dst)], check=True)
        return dst.read_bytes()


class TestChangeLoops(unittest.TestCase):
    def test_fixed_form_option_is_accepted(self):
        src = b"      subroutine s\n      end\n"
        self.assertEqual(change_loops(src, "--fixed-form"), src)

    def test_code_without_loop_macros_is_copied_unchanged(self):
        # CPU builds: DOLOOP2D is a CPP macro and DOEXTEND is OpenACC only
        src = (
            "C comment with a Latin-1 byte: \xe9\n"
            "      subroutine s\n"
            "      do j=1,n\n"
            "        a(j)=0.\n"
            "      enddo\n"
            "      end\n"
        ).encode("latin-1")
        self.assertEqual(change_loops(src), src)

    def test_doloop2d_becomes_a_loop_nest_with_private_scratch_arrays(self):
        src = (
            "      DOLOOP2D(Istr,Iend,Jstr,Jend)\n"
            "        do i=Istr,Iend\n"
            "          FC(i,k)=1.\n"
            "          CF(i,k)=FC(i,k)\n"
            "        enddo\n"
            "      ENDDOLOOP2D\n"
        )
        self.assertEqual(
            change_loops(src.encode()).decode(),
            "      DO j=Jstr,Jend\n"
            "!$acc loop private(CF1D,FC1D) vector\n"
            "        DO i=Istr,Iend\n"
            "          FC1D(k)=1.\n"
            "          CF1D(k)=FC1D(k)\n"
            "      ENDDO\n"
            "      ENDDO\n",
        )

    def test_doloop2d_without_scratch_arrays_has_no_private_clause(self):
        src = (
            "      DOLOOP2D(Istr,Iend,Jstr,Jend)\n"
            "        do i=Istr,Iend\n"
            "          a(i,j)=0.\n"
            "        enddo\n"
            "      ENDDOLOOP2D\n"
        )
        self.assertEqual(
            change_loops(src.encode()).decode(),
            "      DO j=Jstr,Jend\n"
            "        DO i=Istr,Iend\n"
            "          a(i,j)=0.\n"
            "      ENDDO\n"
            "      ENDDO\n",
        )

    def test_doextend_adds_a_k_loop_over_3d_arrays(self):
        src = (
            "          DOEXTEND(k,1,N,FX,FE)\n"
            "            FX(i,j)=FE(i,j)\n"
            "          ENDDOEXTEND\n"
        )
        self.assertEqual(
            change_loops(src.encode()).decode(),
            "      DO k=1,N\n"
            "            FX_3D(i,j,k)=FE_3D(i,j,k)\n"
            "      ENDDO\n",
        )


if __name__ == "__main__":
    unittest.main()
