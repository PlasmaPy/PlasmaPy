"""Mathematical formulas relevant to plasma physics."""

__all__ = ["Fermi_integral", "rot_a_to_b"]

__lazy_modules__ = ["mpmath"]

import numbers

import astropy.units as u
import numpy as np
from mpmath import polylog


def _convert_to_dimensionless(
    value: complex | np.ndarray | u.Quantity, name: str
) -> complex | np.ndarray:
    """Validate a number or array, and remove the units of a |Quantity|."""
    if isinstance(value, u.Quantity):
        return value.to_value(u.dimensionless_unscaled)
    if isinstance(value, numbers.Number | np.ndarray):
        return value
    raise TypeError(f"Improper type {type(value)} given for argument {name}.")


def Fermi_integral(
    x: complex | np.ndarray | u.Quantity,
    j: complex | np.ndarray | u.Quantity,
) -> complex | np.ndarray:
    r"""
    Calculate the complete Fermi-Dirac integral.

    Parameters
    ----------
    x : `float`, `int`, `complex`, `~numpy.ndarray`, or |Quantity|
        Argument of the Fermi-Dirac integral function. If this is a
        |Quantity|, then it must be dimensionless.

    j : `float`, `int`, `complex`, `~numpy.ndarray`, or |Quantity|
        Order/index of the Fermi-Dirac integral function. If this is a
        |Quantity|, then it must be dimensionless. Arrays of ``x`` and
        ``j`` are broadcast together.

    Returns
    -------
    integral : `float`, `complex`, or `~numpy.ndarray`
        Complete Fermi-Dirac integral for given argument and order.

    Raises
    ------
    `TypeError`
        If the argument is invalid.

    `~astropy.units.UnitsError`
        If the argument is a `~astropy.units.Quantity` but is not
        dimensionless.

    `ValueError`
        If the argument is not entirely finite.

    Warnings
    --------
    At present this function is limited to relatively small arguments
    due to limitations in ``mpmath.polylog``.

    Notes
    -----
    The `complete Fermi-Dirac integral
    <https://en.wikipedia.org/wiki/Complete_Fermi-Dirac_integral>`_ is
    defined as:

    .. math::
        F_j (x) = \frac{1}{Γ(j+1)} \int_0^∞ \frac{t^j}{\exp{(t-x)} + 1} dt

    for :math:`j > 0`.

    This is equivalent to the following `polylogarithm
    <https://en.wikipedia.org/wiki/Polylogarithm>`_ function:

    .. math::
        F_j (x) = -Li_{j+1}\left(-e^{x}\right)

    Examples
    --------
    >>> Fermi_integral(0, 0)
    (0.6931471805599453-0j)
    >>> Fermi_integral(1, 0)
    (1.3132616875182228-0j)
    >>> Fermi_integral(1, 1)
    (1.8062860704447743-0j)
    """
    x = _convert_to_dimensionless(x, "x")
    j = _convert_to_dimensionless(j, "j")

    if not isinstance(x, np.ndarray) and not isinstance(j, np.ndarray):
        return -1 * complex(polylog(j + 1, -np.exp(x)))

    x, j = np.broadcast_arrays(x, j)
    integral_arr = np.zeros(x.shape, dtype="complex")
    for idx in np.ndindex(x.shape):
        integral_arr[idx] = -1 * complex(polylog(j[idx] + 1, -np.exp(x[idx])))
    return integral_arr


def rot_a_to_b(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    r"""
    Calculates the 3D rotation matrix that will rotate vector ``a`` to
    be aligned with vector ``b``.

    Parameters
    ----------
    a : `~numpy.ndarray`, shape (3,)
        Vector to be rotated.  Should be a 1D, 3-element unit vector. If
        ``a`` is not normalized, then it will be normalized.

    b : `~numpy.ndarray`, shape (3,)
        Vector representing the desired orientation after rotation.
        Should be a 1D, 3-element unit vector.  If ``b`` is not
        normalized, then it will be.

    Returns
    -------
    R : `~numpy.ndarray`, shape (3,3)
        The rotation matrix that will rotate vector ``a`` onto vector
        ``b``.

    Raises
    ------
    `ValueError`
        If the argument is not of shape (3,).

    Notes
    -----
    The rotation matrix is calculated as follows. Let

    .. math::
        \vec v = \vec a × \vec b

    and let :math:`θ` be the angle between :math:`\vec a` and
    :math:`\vec b` such that the projection of :math:`\vec a` along
    :math:`\vec b` is

    .. math::
        c = \vec a · \vec b

    Then the rotation matrix :math:`R` is

    .. math::
        R = I + v_x + v_x^2 \frac{1}{1 + c}


    where :math:`I` is the identity matrix and :math:`v_x` is the
    skew-symmetric cross-product matrix of :math:`v` defined as

    .. math::
        v_x = \begin{bmatrix}
                0 & -v_3 & v_2 \\
                v_3 & 0 & -v_1 \\
                -v_2 & v_1 & 0
            \end{bmatrix}

    Note that this algorithm fails when :math:`1+c=0`, which occurs when
    :math:`a` and :math:`b` are anti-parallel. However, since the
    correct rotation matrix in this case is simply :math:`R=-I`, this
    function just handles this special case explicitly.

    This algorithm is based on `this discussion
    <https://math.stackexchange.com/questions/180418/calculate-rotation-matrix-to-align-vector-a-to-vector-b-in-3d/476311#476311>`_
    on StackExchange.

    Examples
    --------
    >>> a = np.array([0., 1., 0.])
    >>> b = np.array([1., 0., 0.])
    >>> rot_a_to_b(a, b)
    array([[ 0., -1.,  0.],
           [ 1.,  0.,  0.],
           [ 0.,  0.,  1.]])
    >>> a = np.array([-0.14, 2.2, 3.98])
    >>> b = np.array([9.10, 4.17, -9.35])
    >>> rot_a_to_b(a, b)
    array([[ 0.20118147, -0.9613676 , -0.18787857],
           [-0.30014001,  0.12207629, -0.94605145],
           [ 0.93243873,  0.2467179 , -0.2639854 ]])

    """
    # Normalize and validate both vectors

    a = np.squeeze(a)
    if a.shape != (3,):
        raise ValueError(
            f"Argument 'a' must have shape (3,) but input has shape {a.shape}.",
        )
    a = a / np.linalg.norm(a)

    b = np.squeeze(b)
    if b.shape != (3,):
        raise ValueError(
            f"Argument 'b' must have shape (3,) but input has shape {b.shape}.",
        )
    b = b / np.linalg.norm(b)

    c = np.dot(a, b)

    # Manually handle the case where a and b point in opposite directions
    # Use isclose because float rounding means c may be -0.99999994 instead of -1.
    if np.isclose(c, -1.0, rtol=0.0, atol=1e-6):
        return -np.identity(3)

    axb = np.cross(a, b)
    vskew = np.array(
        [[0, -axb[2], axb[1]], [axb[2], 0, -axb[0]], [-axb[1], axb[0], 0]],
    ).T  # Transpose to get right orientation

    return np.identity(3) + vskew + np.dot(vskew, vskew) / (1 + c)
