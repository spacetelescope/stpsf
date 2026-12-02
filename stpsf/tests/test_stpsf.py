import logging
import os

import numpy as np
import poppy
import pytest
import astropy.units as u

from .. import stpsf_core
from .test_errorhandling import _exception_message_starts_with

_log = logging.getLogger('test_stpsf')
_log.addHandler(logging.NullHandler())


# The following functions are used in each of the test_<SI> files to
# test the individual SIs
def generic_output_test(iname):
    """Basic test: Can we get PSFs of desired size and shape and sampling?

    This is repeated for each SI (probably overkill but let's be thorough.)
    """

    _log.info(f'Testing image output sizes for {iname} ')
    inst = stpsf_core.instrument(iname)
    pxscale = inst.pixelscale
    fov_arcsec = 5.0

    # fov in pixels
    PSF = inst.calc_psf(nlambda=1, fov_pixels=100, oversample=1)
    assert PSF[0].data.shape[0] == 100
    # fov in arcsec
    PSF = inst.calc_psf(nlambda=1, fov_arcsec=fov_arcsec, oversample=1)
    fov_pix = int(np.round(fov_arcsec / pxscale))
    assert PSF[0].data.shape[0] == fov_pix

    # even and odd array sizes, no oversampling
    inst.options['parity'] = 'odd'
    PSF = inst.calc_psf(nlambda=1, fov_arcsec=fov_arcsec, oversample=1)
    assert np.remainder(PSF[0].data.shape[0], 2) == 1

    inst.options['parity'] = 'even'
    PSF = inst.calc_psf(nlambda=1, fov_arcsec=fov_arcsec, oversample=1)
    assert np.remainder(PSF[0].data.shape[0], 2) == 0

    # odd array, even oversampling = even
    inst.options['parity'] = 'odd'
    PSF = inst.calc_psf(nlambda=1, fov_arcsec=fov_arcsec, oversample=2)
    assert np.remainder(PSF[0].data.shape[0], 2) == 0

    # odd array, odd oversampling = odd
    inst.options['parity'] = 'odd'
    PSF = inst.calc_psf(nlambda=1, fov_arcsec=fov_arcsec, oversample=3)
    assert np.remainder(PSF[0].data.shape[0], 2) == 1

    import tempfile

    outputdir = tempfile.gettempdir()
    PSF.writeto(os.path.join(outputdir, 'test_write.fits'), overwrite=True)


def do_test_source_offset(iname, distance=0.5, nsteps=1, theta=0.0, tolerance=0.05, monochromatic=None, display=False):
    """Test source offsets
    Does the star PSF center end up in the desired location?

    The tolerance threshold for success is by default 1/20th of a pixel
    in the SI pixel units. But this can be adjusted by the calling function if needed.

    This is chosen somewhat arbitrarily as pretty good subpixel performance
    for most applications. Trying for greater accuracy would be limited by
    subpixel sampling in the simulations, as well as by the accuracy of the
    centroid measuring function itself.
    """
    _log.info('Calculating shifted image PSFs for ' + iname)

    si = stpsf_core.instrument(iname)
    si.pupilopd = None

    if iname == 'NIRSpec':
        si.image_mask = None  # remove default MSA since it overcomplicates this test.

    oversample = 2

    # Calculations
    shift_req = []
    psfs = []

    # unshifted PSF
    # psfs.append(  nc.calc_psf(nlambda=1, oversample=oversample) )
    # shift_req.append(0)

    steps = np.linspace(0, distance, nsteps + 1)
    for i, value in enumerate(steps):
        si.options['source_offset_r'] = steps[i]
        si.options['source_offset_theta'] = theta
        # nc.options['source_offset_r'] = i*nc.pixelscale*5
        shift_req.append(si.options['source_offset_r'])
        psfs.append(si.calc_psf(nlambda=1, monochromatic=monochromatic, oversample=oversample))

    # Control case: an unshifted image
    cent0 = np.asarray(poppy.measure_centroid(psfs[0]))
    center_pix = (psfs[0][0].data.shape[0] - 1) / 2.0
    assert abs(cent0[0] == center_pix) < 1e-3
    assert abs(cent0[1] == center_pix) < 1e-3
    _log.info('Center of unshifted image: ({:.3f}, {:.3f}) pixels measured'.format(*cent0))
    _log.info(f' vs center of the array is ({center_pix}, {center_pix})')

    if display:
        poppy.display_PSF(psfs[0])

    # Compare to shifted case(s)
    for i in range(1, nsteps + 1):
        if display:
            poppy.display_PSF(psfs[i])

        cent = poppy.measure_centroid(psfs[i])
        rx = shift_req[i] * (-np.sin(theta * np.pi / 180))
        ry = shift_req[i] * (np.cos(theta * np.pi / 180))
        _log.info(f'   Shift_requested:\t({rx:10.3f}, {ry:10.3f}) arcsec')
        shift = (cent - cent0) * (si.pixelscale / oversample)
        _log.info(f'   Shift_achieved: \t({shift[1]:10.3f}, {shift[0]:10.3f}) arcsec')

        deltax = abs(rx - shift[1])
        deltay = abs(ry - shift[0])
        _log.info(f'   X offset:\t{deltax:.3f}\t\tTolerance:\t{si.pixelscale * tolerance:.3f}')
        assert deltax < (si.pixelscale * tolerance)
        _log.info(f'   Y offset:\t{deltay:.3f}\t\tTolerance:\t{si.pixelscale * tolerance:.3f}')
        assert deltay < (si.pixelscale * tolerance)


def test_source_offset_parameter_types(npix=5):
    """ Test various equivalent ways of specifying a source offset:
    either in Cartesian or polar coordinates, as bare floats or as Quantities in angular or pixel units
    """
    nrc = stpsf_core.NIRCam()
    nrc.include_si_wfe = False  # small optimization for a faster test runtime
    nrc.pupilopd = None
    offset_keys = ['source_offset_x', 'source_offset_y', 'source_offset_r', 'source_offset_theta']

    def calc_with_offset(**offset_options):
        # Reuse one instance (its cached optical system / bandpass weights make repeat calls ~10x faster),
        # clearing any offset settings from the previous configuration first.
        for key in offset_keys:
            nrc.options.pop(key, None)
        nrc.options.update(offset_options)
        return nrc.calc_psf(nlambda=1, fov_pixels=npix, add_distortion=False)[0].data

    psf_centered = calc_with_offset()
    psf_bare_floats = calc_with_offset(source_offset_x=0.1, source_offset_y=-0.1)
    assert not np.allclose(psf_centered, psf_bare_floats), "offset should visibly move the PSF"

    psf_cartesian_arcsec = calc_with_offset(source_offset_x=0.1*u.arcsec, source_offset_y=-0.1*u.arcsec)
    assert np.allclose(psf_bare_floats, psf_cartesian_arcsec), "bare floats and arcsec offsets should agree"

    psf_cartesian_pixels = calc_with_offset(source_offset_x=0.1/nrc.pixelscale*u.pixel,
                                            source_offset_y=-0.1/nrc.pixelscale*u.pixel)
    assert np.allclose(psf_bare_floats, psf_cartesian_pixels), "equivalent offsets in arcsec or pixels should agree"

    psf_polar_arcsec_deg = calc_with_offset(source_offset_r=np.sqrt(2)*0.1*u.arcsec, source_offset_theta=-135*u.deg)
    assert np.allclose(psf_bare_floats, psf_polar_arcsec_deg), "equivalent offsets in Cartesian and polar coords in arcsec should agree"

    psf_polar_bare_float = calc_with_offset(source_offset_r=np.sqrt(2)*0.1, source_offset_theta=-135)
    assert np.allclose(psf_bare_floats, psf_polar_bare_float), "equivalent offsets in Cartesian and polar coords as bare floats should agree"

    psf_polar_pixels_rad = calc_with_offset(source_offset_r=np.sqrt(2)*0.1/nrc.pixelscale*u.pixel,
                                            source_offset_theta=-0.75*np.pi*u.radian)
    assert np.allclose(psf_bare_floats, psf_polar_pixels_rad), "equivalent offsets in Cartesian and polar coords in pixels + radians should agree"


def test_source_offset_unit_combinations():
    """Test that source offsets can be specified in allowed units and coordinate
    systems while also triggering expected errors for unintended combinations
    and units.
    """
    inst = stpsf_core.instrument('NIRISS')  # instrument choice shouldn't matter

    # list eligible source offset key suffixes, then test relevant combinations
    cart_keys = ('x', 'y')
    rad_keys = ('r', 'theta')
    all_keys = cart_keys + rad_keys
    option_keys = [(k1, k2) for k1 in all_keys for k2 in all_keys
                   if k1 != k2
                   # since get_optical_system() checks x before y and r before
                   # theta, mandate they appear in that order when together
                   and not (k1 == 'y' and k2 == 'x')
                   # save iterations by not redoing (theta, _) checks when
                   # all (_, theta) are already covered in earlier iterations
                   and not k1 == 'theta']

    # list eligible soruce offset values with no/eligible/ineligible units,
    # then test relevant combinations
    # (theta accepts degree-like units, so pixel *and* kg are ineligible for it)
    units = [1, u.arcsec, u.pixel, u.kg]
    unit_values = [(1.3 * un1, 2.1 * un2) for un1 in units for un2 in units]

    # merge key suffixes and values into list of dicts over which to loop
    options = [{'unit': u, 'key': k} for k in option_keys for u in unit_values]

    for opt in options:
        inst.options[f"source_offset_{opt['key'][0]}"] = opt['unit'][0]
        inst.options[f"source_offset_{opt['key'][1]}"] = opt['unit'][1]

        # test refusal of mixed cartesian and pixel keys
        if ((opt['key'][0] in cart_keys and opt['key'][1] in rad_keys)
            or (opt['key'][0] in rad_keys and opt['key'][1] in cart_keys)
           ):
            with pytest.raises(ValueError,
                               match=r'Offset specified in both cartesian .+'):
                inst.get_optical_system()
        # test refusal of ineligible value units
        elif (isinstance(opt['unit'][0], u.Quantity)
              and opt['unit'][0].unit == u.kg
             ):
            with pytest.raises(ValueError,
                               match=rf"source_offset_{opt['key'][0]} units must be .+"):
                inst.get_optical_system()
        # same as above, with extra test for theta (always the last key)
        elif (isinstance(opt['unit'][1], u.Quantity)
              and (opt['unit'][1].unit == u.kg
                   or (opt['key'][1] == 'theta'
                       and opt['unit'][1].unit == u.pix))
             ):
            with pytest.raises(ValueError,
                               match=rf"source_offset_{opt['key'][1]} units must be .+"):
                inst.get_optical_system()
        # test acceptable key/value combinations
        else:
            optsys = inst.get_optical_system()

        # remove this iteration's source_offset keys so inst can be reused
        inst.options.pop(f"source_offset_{opt['key'][0]}")
        inst.options.pop(f"source_offset_{opt['key'][1]}")


# ------------------ generic infrastructure tests ----------------


def test_opd_selected_by_default():
    """
    Regression test for https://github.com/mperrin/stpsf/issues/73

    Ensure an OPD map is set by default when instantiating an instrument
    """
    instruments = [
        stpsf_core.NIRCam,
        stpsf_core.MIRI,
        stpsf_core.NIRSpec,
        stpsf_core.NIRISS,
        stpsf_core.FGS
    ]
    for InstrumentClass in instruments:
        ins = InstrumentClass()
        assert ins.pupilopd is not None, f'No pupilopd set for {InstrumentClass}'


def test_calc_psf_rectangular_FOV():
    """Test that we can create rectangular FOVs"""
    nc = stpsf_core.instrument('NIRCam')
    nc.pupilopd = None
    nc.filter = 'F212N'

    side = round(2 / nc.pixelscale) * nc.pixelscale
    # pick something that can be done in integer pixels given NIRCam's sampling

    psf = nc.calc_psf(fov_arcsec=(side, 2 * side))
    assert psf[0].data.shape[0] * 2 == psf[0].data.shape[1]

    psf2 = nc.calc_psf(fov_pixels=(100, 200), oversample=1)

    assert psf2[0].data.shape == (100, 200)


def test_cast_to_str():
    nc = stpsf_core.NIRCam()

    assert str(nc) == '<JWST: NIRCam>'


def test_return_intermediates():
    import astropy.io.fits
    import poppy

    nc = stpsf_core.NIRCam()
    nc.image_mask = 'maskswb'
    nc.pupil_mask = 'wedgelyot'

    osys = nc.get_optical_system()

    psf, intermediates = nc.calc_psf(monochromatic=2e-6, return_intermediates=True)
    assert len(intermediates) == len(osys.planes)
    assert isinstance(intermediates[0], poppy.Wavefront)
    assert isinstance(psf, astropy.io.fits.HDUList)


def do_test_set_position_from_siaf(iname, more_apertures=[]):   # TODO have test assert success
    """Test that we can use the mapping from image mask names to
    aperture names to set detector positions automatically when
    image masks are selected."""
    inst = stpsf_core.instrument(iname)
    for im in inst.image_mask_list:
        inst.image_mask = im
    for apname in more_apertures:
        inst.set_position_from_aperture_name(apname)


def test_calc_psf_format_output():
    """Test that requesting only the detector sampled
    PSF returns the correct number of extensions
    """
    nir = stpsf_core.NIRCam()
    nir.options['output_mode'] = 'Detector sampled Image'

    psf = nir.calc_psf(add_distortion=False)
    assert len(psf) == 1

    psf_dist = nir.calc_psf(add_distortion=True)
    assert len(psf_dist) == 2


# ------------------    Utility Function Tests    ----------------------------


def test_instrument():
    stpsf_core.instrument('NIRCam')  # TODO - assert success

    try:
        import pytest
    except ImportError:
        _log.warning('Skipping last step in test_instrument because pytest is not installed.')
        return  # We can't do this next test if we don't have the pytest.raises function.

    with pytest.raises(ValueError) as excinfo:
        stpsf_core.instrument('ACS')
    assert _exception_message_starts_with(excinfo, 'Incorrect instrument name')


def test_calc_or_load_PSF(outputdir=None):
    if outputdir is None:
        import tempfile

        outputdir = tempfile.gettempdir()

    nc = stpsf_core.NIRCam()

    filename = os.path.join(outputdir, 'test_calc_or_load_output.fits')
    if os.path.exists(filename):
        os.unlink(filename)

    f0 = stpsf_core.calc_or_load_PSF(filename, nc, monochromatic=2e-6)
    f0.close()
    assert os.path.exists(filename)

    # this one should not re-calc since the file already exists:
    # TODO - add some checking here of file modification date/times
    f1 = stpsf_core.calc_or_load_PSF(filename, nc, monochromatic=2e-6)
    assert os.path.exists(filename)
    f1.close()

    # this one should recalc since we explicitly ask it to
    f2 = stpsf_core.calc_or_load_PSF(filename, nc, monochromatic=2e-6, clobber=True)
    assert os.path.exists(filename)
    f2.close()


# --------------------------------------------------------------------------------
