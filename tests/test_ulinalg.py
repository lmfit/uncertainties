# Some tests are already performed in test_unumpy (unumpy contains a
# matrix inversion, for instance).  They are not repeated here.

try:
    import numpy
except ImportError:
    import sys

    sys.exit()  # There is no reason to test the interface to NumPy

from uncertainties import unumpy, ufloat
from helpers import uarrays_close, deprecated_ok


def test_list_inverse():
    "Test of the inversion of a square matrix"

    mat_list = [[1, 1], [1, 0]]

    # numpy.linalg.inv(mat_list) does calculate the inverse even
    # though mat_list is a list of lists (and not a matrix).  Can
    # ulinalg do the same?  Here is a test:
    with deprecated_ok():
        mat_list_inv = unumpy.ulinalg.inv(mat_list)

    # More type testing:
    mat_matrix = numpy.asmatrix(mat_list)
    with deprecated_ok():
        assert isinstance(
            unumpy.ulinalg.inv(mat_matrix), type(numpy.linalg.inv(mat_matrix))
        )

    # unumpy.ulinalg should behave in the same way as numpy.linalg,
    # with respect to types:
    mat_list_inv_numpy = numpy.linalg.inv(mat_list)
    assert type(mat_list_inv) == type(mat_list_inv_numpy)

    # The resulting matrix does not have to be a matrix that can
    # handle uncertainties, because the input matrix does not have
    # uncertainties:
    assert not isinstance(mat_list_inv, unumpy.matrix)

    # Individual element check:
    assert isinstance(mat_list_inv[1, 1], float)
    assert mat_list_inv[1, 1] == -1

    x = ufloat(1, 0.1)
    y = ufloat(2, 0.1)
    with deprecated_ok():
        mat = unumpy.matrix([[x, x], [y, 0]])

        # Internal consistency: ulinalg.inv() must coincide with the
        # unumpy.matrix inverse, for square matrices (.I is the
        # pseudo-inverse, for non-square matrices, but inv() is not).
        assert uarrays_close(unumpy.ulinalg.inv(mat), mat.I).all()


def test_list_pseudo_inverse():
    "Test of the pseudo-inverse"

    x = ufloat(1, 0.1)
    y = ufloat(2, 0.1)
    with deprecated_ok():
        mat = unumpy.matrix([[x, x], [y, 0]])

    # Internal consistency: the inverse and the pseudo-inverse yield
    # the same result on square matrices:
    with deprecated_ok():
        assert uarrays_close(mat.I, unumpy.ulinalg.pinv(mat), 1e-4).all()
        assert uarrays_close(
            unumpy.ulinalg.inv(mat),
            # Support for the optional pinv argument is
            # tested:
            unumpy.ulinalg.pinv(mat, 1e-15),
            1e-4,
        ).all()

    # Non-square matrices:
    x = ufloat(1, 0.1)
    y = ufloat(2, 0.1)
    with deprecated_ok():
        mat1 = unumpy.matrix([[x, y]])  # "Long" matrix
        mat2 = unumpy.matrix([[x, y], [1, 3 + x], [y, 2 * x]])  # "Tall" matrix

        # Internal consistency:
        assert uarrays_close(mat1.I, unumpy.ulinalg.pinv(mat1, 1e-10)).all()
        assert uarrays_close(mat2.I, unumpy.ulinalg.pinv(mat2, 1e-8)).all()


def test_pseudo_inverse_hermitian():
    lower = ufloat(1.0, 0.1)
    upper = ufloat(9.0, 0.2)
    result = unumpy.ulinalg.pinv([[3, upper], [lower, 2]], hermitian=True)

    inverse = numpy.array([[0.4, -0.2], [-0.2, 0.6]])
    numpy.testing.assert_allclose(unumpy.nominal_values(result), inverse)
    # The same lower-triangle variable supplies both off-diagonal entries.
    expected = -inverse @ numpy.array([[0, 1], [1, 0]]) @ inverse
    numpy.testing.assert_allclose(
        unumpy.std_devs(result - expected * lower), 0, atol=1e-14
    )


def test_pseudo_inverse_hermitian_rank_one():
    x = ufloat(0.5, 0.1)
    # The effective matrix is v @ v.T for v = [1, x].
    result = unumpy.ulinalg.pinv([[1, x], [x, x**2]], hermitian=True)
    v = numpy.array([1, x.n])
    matrix = numpy.outer(v, v)
    denominator = 1 + x.n**2
    expected = matrix / denominator**2
    derivative = numpy.array([[0, 1], [1, 2 * x.n]]) / denominator**2
    derivative -= 4 * x.n * matrix / denominator**3
    numpy.testing.assert_allclose(unumpy.nominal_values(result), expected)
    numpy.testing.assert_allclose(
        unumpy.std_devs(result - derivative * x), 0, atol=1e-14
    )


def test_pseudo_inverse_hermitian_cutoff():
    x = ufloat(0, 0.1)
    result = unumpy.ulinalg.pinv([[2, 0], [x, 0.5]], rcond=0.4, hermitian=True)

    # Only eigenvalue 2 is retained. Its eigendirection rotates by
    # x / (2 - 0.5) to first order as the lower off-diagonal varies.
    numpy.testing.assert_allclose(unumpy.nominal_values(result), [[0.5, 0], [0, 0]])
    derivative = numpy.array([[0, 1 / 3], [1 / 3, 0]])
    numpy.testing.assert_allclose(
        unumpy.std_devs(result - derivative * x), 0, atol=1e-14
    )
