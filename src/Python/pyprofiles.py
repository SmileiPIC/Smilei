# Some predefined profiles (see doc)

def constant(value, xvacuum=-float("inf"), yvacuum=-float("inf"), zvacuum=-float("inf")):
    global Main
    if len(Main)==0:
        raise Exception("constant profile has been defined before `Main()`")
    if Main.geometry == "1Dcartesian":
        f = lambda x,t=0: value if x>=xvacuum else 0.
    if (Main.geometry == "2Dcartesian" or Main.geometry == "AMcylindrical"):
        f = lambda x,y,t=0: value if (x>=xvacuum and y>=yvacuum) else 0.
    if Main.geometry == "3Dcartesian":
        f = lambda x,y,z,t=0: value if (x>=xvacuum and y>=yvacuum and z>=zvacuum) else 0.
    f.profileName = "constant"
    f.value   = value
    f.xvacuum = xvacuum
    f.yvacuum = yvacuum
    f.zvacuum = zvacuum
    return f
constant._reserved = True

def trapezoidal(max,
                xvacuum=0., xplateau=None, xslope1=0., xslope2=0.,
                yvacuum=0., yplateau=None, yslope1=0., yslope2=0.,
                zvacuum=0., zplateau=None, zslope1=0., zslope2=0. ):
    global Main
    if len(Main)==0:
        raise Exception("trapezoidal profile has been defined before `Main()`")
    if len(Main.grid_length)>0 and xplateau is None: xplateau = Main.grid_length[0]-xvacuum
    if len(Main.grid_length)>1 and yplateau is None: yplateau = Main.grid_length[1]-yvacuum
    if len(Main.grid_length)>2 and zplateau is None: zplateau = Main.grid_length[2]-zvacuum
    def trapeze(max, vacuum, plateau, slope1, slope2):
        def f(position):
            # vacuum region
            if position < vacuum: return 0.
            # linearly increasing density
            elif position < vacuum+slope1: return max*(position-vacuum) / slope1
            # density plateau
            elif position < vacuum+slope1+plateau: return max
            # linearly decreasing density
            elif position < vacuum+slope1+plateau+slope2:
                return max*(1. - ( position - (vacuum+slope1+plateau) ) / slope2)
            # beyond the plasma
            else: return 0.0
        return f
    if   Main.geometry == "1Dcartesian": dim = 1
    elif (Main.geometry == "2Dcartesian" or Main.geometry == "AMcylindrical"): dim = 2
    elif Main.geometry == "3Dcartesian": dim = 3
    fx = trapeze(max, xvacuum, xplateau, xslope1, xslope2)
    f = fx
    if dim > 1:
        fy = trapeze(1. , yvacuum, yplateau, yslope1, yslope2)
        f = lambda x,y: fx(x)*fy(y)
    if dim > 2:
        fz = trapeze(1. , zvacuum, zplateau, zslope1, zslope2)
        f = lambda x,y,z: fx(x)*fy(y)*fz(z)
    f.profileName = "trapezoidal"
    f.value    = max
    f.xvacuum  = xvacuum
    f.xplateau = xplateau
    f.xslope1  = xslope1
    f.xslope2  = xslope2
    if dim > 1:
        f.yvacuum  = yvacuum
        f.yplateau = yplateau
        f.yslope1  = yslope1
        f.yslope2  = yslope2
    if dim > 2:
        f.zvacuum  = zvacuum
        f.zplateau = zplateau
        f.zslope1  = zslope1
        f.zslope2  = zslope2
    return f

def gaussian(max,
             xvacuum=0., xlength=float("inf"), xfwhm=None, xcenter=None, xorder=2,
             yvacuum=0., ylength=float("inf"), yfwhm=None, ycenter=None, yorder=2,
             zvacuum=0., zlength=float("inf"), zfwhm=None, zcenter=None, zorder=2 ):
    import math
    global Main
    if len(Main)==0:
        raise Exception("gaussian profile has been defined before `Main()`")
    if len(Main.grid_length)>0:
        if xlength is None: xlength = Main.grid_length[0]-xvacuum
        if xfwhm   is None: xfwhm   = (Main.grid_length[0]-xvacuum)/3.
        if xcenter is None: xcenter = xvacuum + (Main.grid_length[0]-xvacuum)/2.
    if len(Main.grid_length)>1:
        if ylength is None: ylength = Main.grid_length[1]-yvacuum
        if yfwhm   is None: yfwhm   = (Main.grid_length[1]-yvacuum)/3.
        if ycenter is None: ycenter = yvacuum + (Main.grid_length[1]-yvacuum)/2.
    if len(Main.grid_length)>2:
        if zlength is None: zlength = Main.grid_length[2]-zvacuum
        if zfwhm   is None: zfwhm   = (Main.grid_length[2]-zvacuum)/3.
        if zcenter is None: zcenter = zvacuum + (Main.grid_length[2]-zvacuum)/2.
    def gauss(max, vacuum, length, sigma, center, order):
        def f(position):
            if order == 0: return max
            # vacuum region
            if position < vacuum: return 0.
            # gaussian
            elif position < vacuum+length: return max*math.exp( -(position-center)**order / sigma )
            # beyond
            else: return 0.0
        return f
    if Main.geometry == "1Dcartesian": dim = 1
    if (Main.geometry == "2Dcartesian" or Main.geometry == "AMcylindrical"): dim = 2
    if Main.geometry == "3Dcartesian": dim = 3
    xsigma = (0.5*xfwhm)**xorder/math.log(2.0)
    fx = gauss(max, xvacuum, xlength, xsigma, xcenter, xorder)
    f = fx
    if dim > 1:
        ysigma = (0.5*yfwhm)**yorder/math.log(2.0)
        fy = gauss(1., yvacuum, ylength, ysigma, ycenter, yorder)
        f = lambda x,y: fx(x)*fy(y)
    if dim > 2:
        zsigma = (0.5*zfwhm)**zorder/math.log(2.0)
        fz = gauss(1., zvacuum, zlength, zsigma, zcenter, zorder)
        f = lambda x,y,z: fx(x)*fy(y)*fz(z)
    f.profileName = "gaussian"
    f.value   = max
    f.xvacuum = xvacuum
    f.xlength = xlength
    f.xsigma  = xsigma
    f.xcenter = xcenter
    f.xorder  = xorder
    if dim > 1:
        f.yvacuum = yvacuum
        f.ylength = ylength
        f.ysigma  = ysigma
        f.ycenter = ycenter
        f.yorder  = yorder
    if dim > 2:
        f.zvacuum = zvacuum
        f.zlength = zlength
        f.zsigma  = zsigma
        f.zcenter = zcenter
        f.zorder  = zorder
    return f


def polygonal(xpoints=[], xvalues=[]):
    global Main
    if len(Main)==0:
        raise Exception("polygonal profile has been defined before `Main()`")
    if len(xpoints)!=len(xvalues):
        raise Exception("polygonal profile requires as many points as values")
    if len(Main.grid_length)>0 and len(xpoints)==0:
        xpoints = [0., Main.grid_length[0]]
        xvalues = [1., 1.]
    N = len(xpoints)
    xpoints = [float(x) for x in xpoints]
    xvalues = [float(x) for x in xvalues]
    xslopes = [0. for i in range(1,N)]
    for i in range(1,N):
        if xpoints[i] == xpoints[i-1]: continue
        xslopes[i-1] = (xvalues[i]-xvalues[i-1])/(xpoints[i]-xpoints[i-1])
    def f(x,y=0.,z=0.):
        if x < xpoints[0]: return 0.0;
        for i in range(1,N):
            if x<xpoints[i]: return xvalues[i-1] + xslopes[i-1] * ( x-xpoints[i-1] )
        return 0.
    f.profileName = "polygonal"
    f.xpoints = xpoints
    f.xvalues = xvalues
    f.xslopes = xslopes
    return f

def cosine(base,
           xamplitude=1., xvacuum=0., xlength=None, xphi=0., xnumber=2,
           yamplitude=1., yvacuum=0., ylength=None, yphi=0., ynumber=2,
           zamplitude=1., zvacuum=0., zlength=None, zphi=0., znumber=2):
    import math
    global Main
    if len(Main)==0:
        raise Exception("cosine profile has been defined before `Main()`")

    if len(Main.grid_length)>0 and xlength is None: xlength = Main.grid_length[0]-xvacuum
    if len(Main.grid_length)>1 and ylength is None: ylength = Main.grid_length[1]-yvacuum
    if len(Main.grid_length)>2 and zlength is None: zlength = Main.grid_length[2]-zvacuum

    def cos(base, amplitude, vacuum, length, phi, number):
        def f(position):
            #vacuum region
            if position < vacuum: return 0.
            # profile region
            elif position < vacuum+length:
                return base + amplitude * math.cos(phi + 2.*math.pi * number * (position-vacuum)/length)
            # beyond
            else: return 0.
        return f
    if Main.geometry == "1Dcartesian": dim = 1
    if (Main.geometry == "2Dcartesian" or Main.geometry == "AMcylindrical"): dim = 2
    if Main.geometry == "3Dcartesian": dim = 3
    fx = cos(base, xamplitude, xvacuum, xlength, xphi, xnumber)
    f = fx
    if dim > 1:
        fy = cos(base, yamplitude, yvacuum, ylength, yphi, ynumber)
        f = lambda x,y: fx(x)*fy(y)
    if dim > 2:
        fz = cos(base, zamplitude, zvacuum, zlength, zphi, znumber)
        f = lambda x,y,z: fx(x)*fy(y)*fz(z)
    f.profileName = "cosine"
    f.base        = base
    f.xamplitude  = xamplitude
    f.xvacuum     = xvacuum
    f.xlength     = xlength
    f.xphi        = xphi
    f.xnumber     = float(xnumber)
    if dim > 1:
        f.yamplitude  = yamplitude
        f.yvacuum     = yvacuum
        f.ylength     = ylength
        f.yphi        = yphi
        f.ynumber     = float(ynumber)
    if dim > 2:
        f.zamplitude  = zamplitude
        f.zvacuum     = zvacuum
        f.zlength     = zlength
        f.zphi        = zphi
        f.znumber     = float(znumber)
    return f

def polynomial(**kwargs):
    global Main
    if len(Main)==0:
        raise Exception("polynomial profile has been defined before `Main()`")
    x0 = 0.
    y0 = 0.
    z0 = 0.
    coeffs = dict()
    for k, a in kwargs.items():
        if   k=="x0":
            x0 = a
        elif k=="y0":
            y0 = a
        elif k=="z0":
            z0 = a
        elif k[:5]=="order":
            if type(a) is not list: a = [a]
            order = int(k[5:])
            coeffs[ order ] = a
            if Main.geometry=="1Dcartesian":
                if len(a)!=1:
                    raise Exception("1D polynomial profile must have one coefficient at order "+str(order))
            elif (Main.geometry=="2Dcartesian" or Main.geometry == "AMcylindrical"):
                if len(a)!=order+1:
                    raise Exception("2D polynomial profile must have "+str(order+1)+" coefficients at order "+str(order))
            elif Main.geometry=="3Dcartesian":
                if len(a)!=(order+1)*(order+2)/2:
                    raise Exception("3D polynomial profile must have "+str((order+1)*(order+2)/2)+" coefficients at order "+str(order))
    if Main.geometry=="1Dcartesian":
        def f(x):
            r = 0.
            xx0 = x-x0
            xx = 1.
            currentOrder = 0
            for order, c in sorted(coeffs.items()):
                while currentOrder<order:
                    currentOrder += 1
                    xx *= xx0
                r += c[0] * xx
            return r
    elif (Main.geometry=="2Dcartesian" or Main.geometry == "AMcylindrical"):
        def f(x,y):
            r = 0.
            xx0 = x-x0
            yy0 = y-y0
            xx = [1.]
            currentOrder = 0
            for order, c in sorted(coeffs.items()):
                while currentOrder<order:
                    currentOrder += 1
                    yy = xx[-1]*yy0
                    xx = [ xxx * xx0 for xxx in xx ] + [yy]
                for i in range(order+1): r += c[i]*xx[i]
            return r
    elif Main.geometry=="3Dcartesian":
        def f(x,y,z):
            r = 0.
            xx0 = x-x0
            yy0 = y-y0
            zz0 = z-z0
            xx = [1.]
            currentOrder = 0
            for order, c in sorted(coeffs.items()):
                while currentOrder<order:
                    currentOrder += 1
                    zz = xx[-1]*zz0
                    yy = [ xxx * yy0 for xxx in xx[-currentOrder-1:] ] + [zz]
                    xx = [ xxx * xx0 for xxx in xx ] + yy
                for i in range(len(c)): r += c[i]*xx[i]
            return r
    else:
        raise Exception("polynomial profiles are not available in this geometry yet")
    f.profileName = "polynomial"
    f.x0 = x0
    f.y0 = y0
    f.z0 = z0
    f.orders = []
    f.coeffs = []
    for order, c in sorted(coeffs.items()):
        f.orders.append( order )
        f.coeffs.append( c     )
    return f



def tconstant(start=0.):
    def f(t):
        return 1. if t>=start else 0.
    f.profileName = "tconstant"
    f.start       = start
    return f
tconstant._reserved = True

def ttrapezoidal(start=0., plateau=None, slope1=0., slope2=0.):
    global Main
    if len(Main)==0:
        raise Exception("ttrapezoidal profile has been defined before `Main()`")
    if plateau is None: plateau = Main.simulation_time - start
    def f(t):
        if t < start: return 0.
        elif t < start+slope1: return (t-start) / slope1
        elif t < start+slope1+plateau: return 1.
        elif t < start+slope1+plateau+slope2:
            return 1. - ( t - (start+slope1+plateau) ) / slope2
        else: return 0.0
    f.profileName = "ttrapezoidal"
    f.start       = start
    f.plateau     = plateau
    f.slope1      = slope1
    f.slope2      = slope2
    return f

def tgaussian(start=0., duration=None, fwhm=None, center=None, order=2):
    import math
    global Main
    if len(Main)==0:
        raise Exception("tgaussian profile has been defined before `Main()`")
    if duration is None: duration = Main.simulation_time-start
    if fwhm     is None: fwhm     = duration/3.
    if center   is None: center   = start + duration/2.
    sigma = (0.5*fwhm)**order/math.log(2.0)
    def f(t):
        if t < start: return 0.
        elif t < start+duration: return math.exp( -(t-center)**order / sigma )
        else: return 0.0
    f.profileName = "tgaussian"
    f.start       = start
    f.duration    = duration
    f.sigma       = sigma
    f.center      = center
    f.order       = order
    return f

def tpolygonal(points=[], values=[]):
    global Main
    if len(Main)==0:
        raise Exception("tpolygonal profile has been defined before `Main()`")
    if len(points)==0:
        points = [0., Main.simulation_time]
        values = [1., 1.]
    N = len(points)
    points = [float(x) for x in points]
    values = [float(x) for x in values]
    slopes = [0. for i in range(1,N)]
    for i in range(1,N):
        if points[i] == points[i-1]: continue
        slopes[i-1] = (values[i]-values[i-1])/(points[i]-points[i-1])
    def f(t):
        if t < points[0]: return 0.0;
        for i in range(1,N):
            if t<points[i]: return values[i-1] + slopes[i-1] * ( t-points[i-1] )
        return 0.
    f.profileName = "tpolygonal"
    f.points      = points
    f.values      = values
    f.slopes      = slopes
    return f

def tcosine(base=0., amplitude=1., start=0., duration=None, phi=0., freq=1.):
    import math
    global Main
    if len(Main)==0:
        raise Exception("tcosine profile has been defined before `Main()`")
    if duration is None: duration = Main.simulation_time-start
    def f(t):
        if t < start: return 0.
        elif t < start+duration:
            return base + amplitude * math.cos(phi + freq*(t-start))
        else: return 0.
    f.profileName = "tcosine"
    f.base        = base
    f.amplitude   = amplitude
    f.start       = start
    f.duration    = duration
    f.phi         = phi
    f.freq        = freq
    return f

def tpolynomial(**kwargs):
    t0 = 0.
    coeffs = dict()
    for k, a in kwargs.items():
        if   k=="t0":
            t0 = a
        elif k[:5]=="order":
            order = int(k[5:])
            try: coeffs[ order ] = a*1.
            except: raise Exception("tpolynomial profile must have one coefficient per order")
    def f(t):
        r = 0.
        tt0 = t-t0
        tt = 1.
        currentOrder = 0
        for order, c in sorted(coeffs.items()):
            while currentOrder<order:
                currentOrder += 1
                tt *= tt0
            r += c * tt
        return r
    f.profileName = "tpolynomial"
    f.t0 = t0
    f.orders = []
    f.coeffs = []
    for order, c in sorted(coeffs.items()):
        f.orders.append( order )
        f.coeffs.append( c     )
    return f

def tsin2plateau(start=0., fwhm=0., plateau=None, slope1=None, slope2=None):
    import math
    global Main
    if len(Main)==0:
        raise Exception("tsin2plateau profile has been defined before `Main()`")
    if plateau is None: plateau = 0 # default is a simple sin2 profile (could be used for a 2D or 3D laserPulse too)
    if slope1 is None: slope1 = fwhm
    if slope2 is None: slope2 = slope1
    def f(t):
        if t < start:
            return 0.
        elif (t < start+slope1) and (slope1!=0.):
            return math.pow( math.sin(0.5*math.pi*(t-start)/slope1) , 2 )
        elif t < start+slope1+plateau:
            return 1.
        elif t < start+slope1+plateau+slope2 and (slope2!=0.):
            return math.pow(  math.cos(0.5*math.pi*(t-start-slope1-plateau)/slope2) , 2 )
        else:
            return 0.
    f.profileName = "tsin2plateau"
    f.start       = start
    #f.fwhm        = fwhm
    f.plateau     = plateau
    f.slope1      = slope1
    f.slope2      = slope2
    return f


def transformPolarization(polarization_phi, ellipticity):
    from math import pi, sqrt, sin, cos, tan, atan2
    e2 = ellipticity**2
    p = (1.-e2)*sin(2.*polarization_phi)/2.
    dephasing = atan2(ellipticity, p)
    amplitude = sqrt(1./(1.+e2))
    c2 = cos(polarization_phi)**2
    s2 = 1. - c2
    amplitudeY = amplitude * sqrt(c2 + e2*s2)
    amplitudeZ = amplitude * sqrt(s2 + e2*c2)
    return [dephasing, amplitudeY, amplitudeZ]

def LaserPlanar1D( box_side="xmin", a0=1., omega=1.,
        polarization_phi=0., ellipticity=0., time_envelope=tconstant(),phase_offset=0.):
    # Polarization and amplitude
    [dephasing, amplitudeY, amplitudeZ] = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= a0 * omega
    amplitudeZ *= a0 * omega
    # Create Laser
    Laser(
        box_side        = box_side,
        omega          = omega,
        chirp_profile  = tconstant(),
        time_envelope  = time_envelope,
        space_envelope = [ amplitudeZ, amplitudeY ],
        phase          = [ dephasing-phase_offset, -phase_offset ],
        delay_phase    = [ 0., dephasing ]
    )

def LaserEnvelopePlanar1D( a0=1., omega=1., time_envelope=tconstant(),
        envelope_solver = "explicit",box_side = "inside",Envelope_boundary_conditions = [["reflective"]],
        polarization_phi = 0.,ellipticity = 0.):
    assert box_side in ("xmin", "inside"), "LaserEnvelopePlanar1D: box_side must be either 'inside' or 'xmin'."
    import numpy as np

    def spatial_envelope1D(x):
        polarization_amplitude_factor = 1/np.sqrt(1.+ellipticity**2)
        return (a0*polarization_amplitude_factor)
    
    if (box_side=="inside"):
        def envelope_profile(x,t):
            return (1.+0.j)*spatial_envelope1D(x)*( time_envelope(t) )
    else: # box_side = "xmin"
        def envelope_profile(t):
            return (1.+0.j)*spatial_envelope1D(0)*( time_envelope(t) )

    # Create Laser Envelope
    LaserEnvelope(
        omega                        = omega,
        envelope_profile             = envelope_profile,
        envelope_solver              = envelope_solver,
        box_side                     = box_side,
        Envelope_boundary_conditions = Envelope_boundary_conditions,
        polarization_phi             = polarization_phi,
        ellipticity                  = ellipticity
    )


def LaserGaussian2D( box_side="xmin", a0=1., omega=1., focus=None, waist=3., incidence_angle=0.,
        polarization_phi=0., ellipticity=0., time_envelope=tconstant(), phase_offset=0.):
    from math import pi, cos, sin, tan, atan, sqrt, exp
    assert len(focus)==2, "LaserGaussian2D: focus must be a list of length 2."
    global Main
    assert len(Main)==1, "LaserGaussian2D profile has been defined before `Main()`"
    grid_length = Main.grid_length
    # Polarization and amplitude
    dephasing, amplitudeZ, amplitudeY = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= a0 * omega
    amplitudeZ *= a0 * omega
    delay_phase = [0., dephasing]
    # Injection on ymin/ymax
    if box_side[0] == "y":
        focus = focus[::-1]
        grid_length = grid_length[::-1]
        amplitudeY = -amplitudeY
    # Injection on max boundary
    if box_side.endswith("max"):
        focus[0] = grid_length[0] - focus[0]
    # Space and phase envelopes
    Zr = omega * waist**2/2.
    if incidence_angle == 0.:
        w  = sqrt(1./(1.+(focus[0]/Zr)**2))
        invWaist2 = (w/waist)**2
        coeff = -omega * focus[0] * w**2 / (2.*Zr**2)
        def spatial(y):
            return sqrt(w) * exp( -invWaist2*(y-focus[1])**2 )
        def phase(y):
            return coeff * (y-focus[1])**2
    else:
        invZr  = sin(incidence_angle) / Zr
        invZr2 = invZr**2
        invZr3 = (cos(incidence_angle) / Zr)**2 / 2.
        invWaist2 = (cos(incidence_angle) / waist)**2
        omega_ = omega * sin(incidence_angle)
        Y1 = focus[1] + focus[0]/tan(incidence_angle)
        Y2 = focus[1] - focus[0]*tan(incidence_angle)
        amplitudeY *= cos(incidence_angle)
        def spatial(y):
            w2 = 1./(1. + invZr2*(y-Y1)**2)
            return sqrt(sqrt(w2)) * exp( -invWaist2*w2*(y-Y2)**2 )
        def phase(y):
            dy = y-Y1
            return omega_*dy*(1.+ invZr3*(y-Y2)**2/(1.+invZr2*dy**2)) - 0.5*atan(invZr*dy)
        # Adjust the phase to match that of a laser that could come from another face
        if Y2 < 0:
            distance_to_boundary = focus[1] / sin(incidence_angle)
        elif Y2 < grid_length[1]:
            distance_to_boundary = focus[0] / cos(incidence_angle)
        else:
            distance_to_boundary = (focus[1] - grid_length[1]) / sin(incidence_angle)
        phase_offset -= omega * distance_to_boundary - 0.5*atan(distance_to_boundary/Zr)
    # Create Laser
    Laser(
        box_side       = box_side,
        omega          = omega,
        chirp_profile  = tconstant(),
        time_envelope  = time_envelope,
        space_envelope = [ lambda y:amplitudeY*spatial(y), lambda y:amplitudeZ*spatial(y) ],
        phase          = [ lambda y:phase(y)-phase_offset+delay_phase[1], lambda y:phase(y)-phase_offset+delay_phase[0] ],
        delay_phase    = delay_phase
    )

def LaserSquareFlattenedGaussian2D( box_side="xmin", a0=1., omega=1., focus=None, waist=3., incidence_angle=0.,
        polarization_phi=0., ellipticity=0., time_envelope=tconstant(), phase_offset=0.,
        order_N=10,flattened_intensity_position="far_from_focus"):
    import numpy as np
    import scipy.special as sp
    global Main
    assert len(Main)==1, "LaserSquareFlattenedGaussian2D profile has been defined before `Main()`"
    assert len(focus)==2, "LaserSquareFlattenedGaussian2D: focus must be a list of length 2."
    assert isinstance(order_N, int), "LaserSquareFlattenedGaussian2D: order_N must be an integer."
    assert (
            flattened_intensity_position == "far_from_focus"
            or flattened_intensity_position == "at_focus"
           ), (
           "LaserSquareFlattenedGaussian2D: flattened_intensity_position must be either 'at_focus' or 'far_from_focus'."
           )

    # Polarization and amplitude
    dephasing, amplitudeZ, amplitudeY = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= a0 * omega
    amplitudeZ *= a0 * omega
    delay_phase = [0., dephasing]

    # Work in a frame where the laser always enters from "xmin":
    # first coordinate = normal to the injection boundary, second = along the boundary
    # (same convention as LaserGaussian2D). A copy is made so the user's list is not modified.
    focus       = list(focus)
    grid_length = list(Main.grid_length)
    # Injection on ymin/ymax
    if box_side[0] == "y":
        focus       = focus[::-1]
        grid_length = grid_length[::-1]
        amplitudeY  = -amplitudeY
    # Injection on max boundary
    if box_side.endswith("max"):
        focus[0]    = grid_length[0] - focus[0]

    # The magnetic field is perpendicular to the propagation direction,
    # only its component tangential to the boundary is injected
    amplitudeY *= np.cos(incidence_angle)

    # Distance, along the beam axis, from the point where the axis crosses the boundary of
    # the box to the focus. It defines the reference point where the carrier phase and
    # the time envelope are not shifted (as in LaserGaussian2D).
    # For incidence_angle=0 this point is (0, focus[1])
    if incidence_angle == 0.:
        distance_to_boundary = focus[0]
    else:
        y_axis_on_boundary = focus[1] - focus[0]*np.tan(incidence_angle)
        if y_axis_on_boundary < 0:
            distance_to_boundary = focus[1] / np.sin(incidence_angle)
        elif y_axis_on_boundary < grid_length[1]:
            distance_to_boundary = focus[0] / np.cos(incidence_angle)
        else:
            distance_to_boundary = (focus[1] - grid_length[1]) / np.sin(incidence_angle)
    longitudinal_coordinate_reference = -distance_to_boundary

    # Waist and Rayleigh length
    waist_corrected = (
                       waist * np.sqrt(order_N + 1) if flattened_intensity_position == "far_from_focus"
                       else waist / np.sqrt(order_N + 1)
                       )
    # Effective Rayleigh length, normalized
    x_R  = omega * waist_corrected**2/2.

    # Store the Hermite-Gauss (HG) mode coefficients
    cn = np.zeros(order_N+1)
    for n in range(order_N+1):
        m_values = np.arange(n, order_N+1)
        # computing this in log scale and then using the exponential
        # avoids overflow for high order_N
        # remember that gamma(n+1)=n!
        log_terms = (
                    -3*m_values*np.log(2.)
                    + sp.gammaln(2*m_values+1)
                    - sp.gammaln(m_values+1)
                    - sp.gammaln(m_values-n+1))
        cn[n] = np.sum(np.exp(log_terms - np.max(log_terms))) \
                    * np.exp(np.max(log_terms) - sp.gammaln(2*n+1))

    # The HG mode coefficients have alternating signs
    # if the flattened profile is far from focus
    if flattened_intensity_position == "far_from_focus":
        cn = cn*(-1.)**np.arange(order_N+1)

    # Normalizing quantity to have a normalized peak field before the multiplication by a0
    # This recursive way of computing it avoids the overflow given by a brute force calculation
    # of the factorial
    def S_N(order_N):
        S = 0.0
        k = 1.0  # k_0 = 1
        for m in range(0, order_N+1):
            S += k
            # update a -> a_{m+1}
            k *= (2*m + 1) / (2*(m + 1))
        return S

    normalization_constant = 1. if (flattened_intensity_position=="at_focus") else S_N(order_N)

    # Store Hermite polynomials
    def even_hermite_polynomials(x, order_N):
        # Returns an array of Hermite polynomials with even index using recursion relations
        H_even = np.empty((order_N+1,) + np.shape(x), dtype=float)
        H0 = np.ones_like(x)
        H_even[0] = H0
        if order_N == 0:
            return H_even
        H1   = 2*x
        Hnm2 = H0
        Hnm1 = H1
        even = 1

        for k in range(1, 2*order_N):
            Hn = 2*x*Hnm1 - 2*k*Hnm2
            Hnm2 = Hnm1
            Hnm1 = Hn
            if (k+1) % 2 == 0:
                H_even[even] = Hn
                even += 1

        return H_even

    # Coordinates of a point (0, y) of the injection boundary in the beam frame:
    # longitudinal = along the propagation axis, relative to the focus (negative before focus)
    # transverse   = distance from the propagation axis
    cos_angle = np.cos(incidence_angle)
    sin_angle = np.sin(incidence_angle)
    def beam_frame_coordinates(y):
        longitudinal_coordinate = -focus[0]*cos_angle + (y-focus[1])*sin_angle
        transverse_coordinate   =  focus[0]*sin_angle + (y-focus[1])*cos_angle
        return longitudinal_coordinate, transverse_coordinate

    # Square flattened Gauss definition in 2D Cartesian geometry, in the beam frame
    # Compared to a 3D definition, the amplitude decreases as 1/sqrt(w(x)/w0) instead of 1/(w(x)/w0)
    # and the Gouy phase is different
    def rectangular_flattened_Gaussian_beam2D(longitudinal_coordinate, transverse_coordinate):
        # the coordinates can be numbers or arrays: they are treated as arrays (at least 1 element)
        # so that the mask below always works, and the result is given back with the shape of the inputs
        input_shape    = np.broadcast(longitudinal_coordinate, transverse_coordinate).shape
        longitudinal_coordinate, transverse_coordinate = np.broadcast_arrays(
                                                         np.atleast_1d(np.asarray(longitudinal_coordinate, dtype=float)),
                                                         np.atleast_1d(np.asarray(transverse_coordinate,   dtype=float)))
        # HG mode waist
        w              = waist_corrected * np.sqrt(1 + (longitudinal_coordinate/x_R)**2)
        # HG mode Gouy phase argument, to multiply by the the mode factor
        Gouy_phase_arg = np.arctan2(longitudinal_coordinate, x_R)
        # HG mode curved wavefront
        one_ov_R       = longitudinal_coordinate / (longitudinal_coordinate**2 + x_R**2)
        curved_phase   = np.exp(1j * omega * transverse_coordinate**2 * one_ov_R / 2 )
        # HG mode exponential decay
        exp_transverse = np.exp(-transverse_coordinate**2 / w**2)
        # Precompute the Hermite polynomials
        mask           = exp_transverse > 0.
        scaled_transverse_coordinate = np.sqrt(2) * transverse_coordinate / w
        H = np.zeros((order_N+1,) + transverse_coordinate.shape, dtype=float)
        if np.any(mask):
            # Only evaluate Hermite polynomials where the Gaussian has not underflown to zero
            H[:, mask] = even_hermite_polynomials(scaled_transverse_coordinate[mask], order_N)
            # Convert the nan to zero, that can happen only when the exponential is ~0
            H          = np.nan_to_num(H,nan=0.0,posinf=0.0,neginf=0.0)
        # Sum the HG modes parts that change for each mode
        HG_field = np.zeros(transverse_coordinate.shape, dtype=complex)
        for n in range(0, order_N+1):
            HG_field += cn[n] * H[n] * np.exp(-1j*(2*n+1/2.)*Gouy_phase_arg)
        # Multiply the result by the part in common for all modes
        HG_field = HG_field * exp_transverse * curved_phase * np.sqrt(waist_corrected/w)

        return (HG_field/normalization_constant).reshape(input_shape)[()]

    # On the injection boundary, the transverse part of the field is multiplied by the time profile
    # and by the carrier, both evaluated at the retarded time of each point of the boundary.
    # Neither the transverse part nor the delay of each point change in time:
    # to avoid recalculating them at each timestep,
    # a dictionary is created to store previously computed values of the transverse profile and of the delay.
    # If a new y coordinate is encountered, it is added to the dictionary with the
    # corresponding values of the transverse profile and of the delay.
    # By and Bz are computed on different grids (primal and dual):
    # their y coordinates are simply different entries of the dictionary.
    # This makes the laser injection quicker, especially for high order_N.
    spatial_field_and_delay_on_boundary = {}
    def spatial_field_and_delay(y):
        longitudinal_coordinate, transverse_coordinate = beam_frame_coordinates(np.asarray(y, dtype=float))
        spatial_field = rectangular_flattened_Gaussian_beam2D(longitudinal_coordinate, transverse_coordinate)
        delay         = longitudinal_coordinate - longitudinal_coordinate_reference
        return spatial_field, delay

    # Complex field on the injection boundary.
    # A point of the boundary further along the propagation axis than the reference point
    # (positive delay) is reached later by the pulse: both the carrier and the time envelope
    # are retarded, so the pulse front stays perpendicular to the propagation direction.
    # For incidence_angle=0 the delay is zero everywhere on the boundary.
    def complex_field_on_boundary(y, t):
        if np.ndim(y) > 0:
            # call with arrays: no caching
            spatial_field, delay = spatial_field_and_delay(y)
        else:
            if y not in spatial_field_and_delay_on_boundary:
                # first time this y is met: compute the transverse part and the delay and store them
                spatial_field_and_delay_on_boundary[y] = spatial_field_and_delay(y)
            spatial_field, delay = spatial_field_and_delay_on_boundary[y]
        if incidence_angle == 0.:
            # no delay along the boundary: time_envelope is called with a scalar, as before
            retarded_time       = t
            time_envelope_value = time_envelope(t)
        else:
            retarded_time       = t - delay
            time_envelope_value = time_envelope(retarded_time)
        return ( spatial_field
                 * time_envelope_value
                 * np.exp(-1j*omega*retarded_time)
                 * np.exp(-1j*phase_offset) )

    # define the Laser on the boundary through the space_time profile of By and Bz
    # (the argument named y is the coordinate along the injection boundary: y for xmin/xmax, x for ymin/ymax)
    def By_profile(y,t):
        return amplitudeY*np.real(complex_field_on_boundary(y,t)*np.exp(1j*delay_phase[1]))
    def Bz_profile(y,t):
        return amplitudeZ*np.real(complex_field_on_boundary(y,t)*np.exp(1j*delay_phase[0]))

    # Create Laser
    Laser(
        box_side           = box_side,
        space_time_profile = [ By_profile, Bz_profile ]
    )

def rotation(x,y,ang) :
    '''
    Lineare tranformation: Rotation matrix
    (x,y)->(x',y')
    '''
    from math import cos, sin
    xrot = +cos(ang)*x + sin(ang)*y
    yrot = -sin(ang)*x + cos(ang)*y
    return xrot,yrot

def transform(x,y,xf,yf,L,ang) :
    '''
    Function to transform coordinate of laser-RPP formula
    x,y : Lab/Simulation box coordinate
    X,Y : Coordinate where X is the propagation axis of the laser, Y is transvers axis
    X,Y are rotated and translated coordinate in order the user define the 'focal spot' xf,yf in box coordinate and the angle of incidence with respect of x-axis of the simulated box
    '''
    from math import cos,sin,tan
    X,Y = rotation(x,y,ang)
    X = X+(L-xf/cos(ang))-(yf-tan(ang)*xf)*sin(ang)
    Y = Y-(yf-tan(ang)*xf)*cos(ang)
    return X,Y

def LaserSmoothing2D(box_side="xmin", a0=1., omega=1., focus=None, incidence_angle=0.,polarization_phi=0.,ellipticity=0.,phase_zero=0.,
               Lf=3.00e6,fnumber=8.00,
               N=6,rpp_random_seed=42,
               temporal_smoothing=None,
               omega_m=0.,modulation_depth=0,spectral_profile=lambda w: 1.,frequency_comb=False,mode_locking=False,
               temporal_freq_random_seed=1789,temporal_phi_random_seed=1793,
               rpp_per_mode=False,rpp_seed_per_mode=[42],
               omega_m_trans=0.,modulation_depth_trans=0,mode2generate_trans=None,chirp_profile=tconstant(),
               omega_m_longi=0.,modulation_depth_longi=0,mode2generate_longi=None,
               space_envelope=lambda y:1.,time_envelope=tconstant()):
    '''
    Default values are in code units
    incidence_angle in radian
    a0                     : Maximum of the envelope at focal spot for 1 speckle (i.e. N=40 and no random phase between element, or N=1). Otherwise, for N=40, a = a0/sqrt(N=40) in the simulation box.
    Lf                     : Longueur focale without SSD
    fnumber                : F-number
    N                      : Number of phase plate element
    rpp_random_seed        : Seed in order to have a Random Phase Plate (None is = no random, all element have zero phase-shift),
    temporal_smoothing     : None/'Broadband'/'TSSD'/'LSSD'
    omega_m                : modulation frequency for Broadband Laser
    modulation_depth       : depth 'm' of modulation and frequency bandwith = 2m for Broadband Laser
    frequency_comb         : False/True mode are equally spaced (modulation time) or not (no modulation time)
    mode_locking           : False/True mode have randomly chosen phase or not
    rpp_per_mode           : False/'Stardriver'/'ISI' : Same RPP for each mode / Change the RPP for each mode / Phase delay per mode
    rpp_seed_per_mode      : Seed for RRP or [parameter] for ISI echelon
    omega_m_trans          : modulation frequency for transverse TSSD
    omega_m_longi          : modulation frequency for longitudinal LSSD
    modulation_depth_trans : depth 'm' of modulation and frequency bandwith = 2m for transverse SSD
    modulation_depth_longi : depth 'm' of modulation and frequency bandwith = 2m for longitudinal SSD
    '''
    import numpy as np
    from math import pi, sqrt, cos, sin, tan, fabs
    from cmath import exp,rect,polar
    from scipy.special import erf,jv
    
    global Main

    if temporal_smoothing==None:
        omega_m=0.
        modulation_depth=0
        omega_m_trans=0.
        modulation_depth_trans=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='Broadband':
        omega_m_trans=0.
        modulation_depth_trans=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='TSSD':
        omega_m=0.
        modulation_depth=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='LSSD':
        omega_m=0.
        modulation_depth=0
        omega_m_trans=0.
        modulation_depth_trans=0

    if len(Main)==0:
        raise Exception("LaserSmoothing2D profile has been defined before `Main()`") 
        
    k0 = omega
    waist = fnumber*N*(2.00*pi/omega)
    D = Lf/fnumber #taille lame de phase
    d = D/N #taille element lame de phase
    R = sqrt(waist*d/pi)

    x_focus,y_focus = focus[0],focus[1]

    El = (a0*omega/N)/np.sqrt(k0*d**2/(2*Lf*np.pi**2))
    # Polarization and amplitude
    dephasing, amplitudeZ, amplitudeY = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= El * cos(incidence_angle)
    amplitudeZ *= El
    delay_phase = [0., dephasing]

    krpp = np.linspace(-D/2,D/2,N+1)
    phik = np.zeros(N)
    if rpp_random_seed != None :
        np.random.seed(rpp_random_seed) # Meme suite de nombre aleatoire utilisee pour comparer des cas avec meme lame de phase
        phikinit = np.random.rand(N)
        for i in range(0,N):
            phik[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi

    m_broadband = modulation_depth
    m_trans = modulation_depth_trans
    m_longi = modulation_depth_longi
    alpha_t = 2*pi/D
    alpha_x = 1/omega

    modes_trans = range(-m_trans,m_trans+1,1)
    modes_longi = range(-m_longi,m_longi+1,1)
    modes_broadband = range(-m_broadband,m_broadband+1,1)
    
    if temporal_smoothing=='Broadband':
        if frequency_comb :
            mode_offsets = np.zeros(len(modes_broadband))
        else :
            np.random.seed(temporal_freq_random_seed)
            mode_offsets = np.random.uniform(-0.5,0.5,len(modes_broadband))
        if mode_locking :
            phase_w = np.zeros(len(modes_broadband)) 
        else :
            np.random.seed(temporal_phi_random_seed)
            phase_w = 2*pi*np.random.rand(len(modes_broadband))

        # Legacy
        # Ebb = np.ones(len(modes_broadband))/np.sqrt(len(modes_broadband))

        if not callable(spectral_profile):
            raise Exception("spectral_profile must be a callable function of omega, e.g. lambda w: 1.")
        
        # Example 1 for intensity spectrum : Gaussian
        # sigma = 10 * omega_m
        # spectral_profile = lambda w: np.exp(-(w - omega)**2 / (2*sigma**2))
        # Example 2 for intensity spectrum : Lorentzian
        # gamma = 5 * omega_m
        # spectral_profile = lambda w: gamma / ((w - omega)**2 + gamma**2)
        # Default : Flat
        # spectral_profile = lambda w: 1.
        
        Ebb = np.array([spectral_profile(omega * (1. + (mode + mode_offsets[int(mode+m_broadband)]) * omega_m / omega)) for mode in modes_broadband])
        # Normalization : sum of all spectral intensity line = 1
        Ebb = Ebb / np.sqrt(np.sum(Ebb**2))
            

    def ERPP(y,imode,imode_t,imode_l,phik) :
        '''
        Formula (24) of "Cross-beam energy transfer between spatially smoothed laser beams" [A. Oudin, A. Debayle, C. Ruyer]
        Spatial envelope definition at x=0 of the simulation domain.
        For a fixed SSD mode. SSD is treated as a Laser() superposition at different frequency.
        '''

        X,Y = transform(0,y,x_focus,y_focus,Lf,incidence_angle)

        Lfw = Lf*(1+alpha_x*imode_l*omega_m_longi)
        # K   = sqrt( fabs( k0/(2*X) - 1/R**2 ) )
        K = sqrt( fabs( k0*(Lfw-X)/(2*X*Lfw) ) )
        sum_erfm = 0+0*1j
        factm    = 0+0*1j

        if (temporal_smoothing == None) & ((imode_t != 0) | (imode_l != 0)):
            raise Exception("Input inconsistency : No temporal smoothing selected but non-zero 'modulation depth'")

        # Valid for X<L
        if X<Lfw :
            factm = (1/np.sqrt(pi))*0.5*sqrt(Lfw/(Lfw-X))*exp( -1j*k0*Y**2/(2*(Lfw-X)) + 1j*(imode_t*alpha_t*Y-(imode_t*alpha_t)**2*X/(2*k0))*Lfw/(Lfw-X)) # Phase RPP+TSSD
            for n in range (0,N):
                  # sum_erfm += (erf(exp(-1j*pi/4)*K*(krpp[n+1]-(Y-imode_t*alpha_t*X/k0)*k0/2/X/K**2)) - erf(exp(-1j*pi/4)*K*(krpp[n]-(Y-imode_t*alpha_t*X/k0)*k0/2/X/K**2)))*exp(1j*phik[n])
                  sum_erfm += (erf(exp(-1j*pi/4)*K*(krpp[n+1]-(Y-imode_t*alpha_t*X/k0)*Lfw/(Lfw-X))) - erf(exp(-1j*pi/4)*K*(krpp[n]-(Y-imode_t*alpha_t*X/k0)*Lfw/(Lfw-X))))*exp(1j*phik[n])
        # At focus
        elif X==Lfw :
           factm = exp(-1j*pi*0.25)*sqrt(k0*d*d/(2*pi*pi*Lfw))*exp(1j*k0*Y**2/(2*Lfw))*sin(k0*d/(2*Lfw)*(Y-imode_t*alpha_t*X/k0))/(k0*d/(2*Lfw)*(Y-imode_t*alpha_t*X/k0))
           for n in range (0,N):
               sum_erfm += exp(1j*phik[n]-1j*k0/Lfw*(Y-imode_t*alpha_t*X/k0)*(krpp[n+1]+krpp[n])/2)
        # Beyond focus
        else :
            factm = (1/np.sqrt(pi))*0.5*exp(-1j*pi*0.5)*sqrt(Lfw/fabs(Lfw-X))*exp(-1j*k0*Y**2/(2*(Lfw-X)) + 1j*(imode_t*alpha_t*Y-(imode_t*alpha_t)**2*X/(2*k0))*Lfw/(Lfw-X)) # Phase RPP+TSSD
            for n in range (0,N):
                # sum_erfm += (erf(exp(+1j*pi/4)*fabs(K)*(krpp[n+1]-k0*(Y-imode_t*alpha_t*X/k0)/2/X/K**2)) - erf(exp(+1j*pi/4)*fabs(K)*(krpp[n]-k0*(Y-imode_t*alpha_t*X/k0)/2/X/K**2)))*exp(1j*phik[n]) # Somme des erf
                sum_erfm += (erf(exp(+1j*pi/4)*fabs(K)*(krpp[n+1]-(Y-imode_t*alpha_t*X/k0)*Lfw/(Lfw-X))) - erf(exp(+1j*pi/4)*fabs(K)*(krpp[n]-(Y-imode_t*alpha_t*X/k0)*Lfw/(Lfw-X))))*exp(1j*phik[n])

        if temporal_smoothing==None:
            Einit = sum_erfm*factm*exp(1j*k0*X)#*exp(1j*k0*X*imode_l*omega_m_longi/k0)*exp(1j*k0*X*imode_t*omega_m_trans/k0)
        elif (temporal_smoothing=='TSSD') | (temporal_smoothing=='LSSD'):
            Einit = jv(imode_t,m_trans)*jv(imode_l,m_longi)*sum_erfm*factm*exp(1j*k0*X)*exp(1j*k0*X*imode_l*omega_m_longi/k0)*exp(1j*k0*X*imode_t*omega_m_trans/k0)
        elif temporal_smoothing=='Broadband':
            Einit = Ebb[imode]*sum_erfm*factm*exp(1j*k0*X)*exp(1j*phase_w[imode])*exp(1j*k0*X*imode*omega_m/k0)
        else :
            raise Exception("Temporal_smoothing method not implemented yet")

        Amp,Phase = polar(Einit)
        return Amp,Phase

    def ERPP_ampBz(y,imode_,imode_t_,imode_l_,phik_) :
        return amplitudeZ*space_envelope(y)*ERPP(y,imode=imode_,imode_t=imode_t_,imode_l=imode_l_,phik=phik_)[0]
    def ERPP_ampBy(y,imode_,imode_t_,imode_l_,phik_) :
        return amplitudeY*space_envelope(y)*ERPP(y,imode=imode_,imode_t=imode_t_,imode_l=imode_l_,phik=phik_)[0]
    def ERPP_phaseBz(y,imode_,imode_t_,imode_l_,phik_) :
        return ERPP(y,imode=imode_,imode_t=imode_t_,imode_l=imode_l_,phik=phik_)[1]-phase_zero+delay_phase[0]
    def ERPP_phaseBy(y,imode_,imode_t_,imode_l_,phik_) :
        return ERPP(y,imode=imode_,imode_t=imode_t_,imode_l=imode_l_,phik=phik_)[1]-phase_zero+delay_phase[1]

    # Encapsulated function to avoid warning
    def _mk_amp_By(im, it, il, pk):
        return lambda y: ERPP_ampBy(y, imode_=im, imode_t_=it, imode_l_=il, phik_=pk)
    def _mk_amp_Bz(im, it, il, pk):
        return lambda y: ERPP_ampBz(y, imode_=im, imode_t_=it, imode_l_=il, phik_=pk)
    def _mk_phase_By(im, it, il, pk):
        return lambda y: ERPP_phaseBy(y, imode_=im, imode_t_=it, imode_l_=il, phik_=pk)
    def _mk_phase_Bz(im, it, il, pk):
        return lambda y: ERPP_phaseBz(y, imode_=im, imode_t_=it, imode_l_=il, phik_=pk)

    fct_amp_By = []
    fct_amp_Bz = []
    fct_phase_By = []
    fct_phase_Bz = []

    if temporal_smoothing=='Broadband':
        phik_base = phik.copy()
        for mode in modes_broadband :
            if rpp_per_mode=='Stardriver':
                if len(rpp_seed_per_mode)!=len(modes_broadband):
                    raise Exception("len(rpp_seed_per_mode): "+str(len(rpp_seed_per_mode))+". len(modes_broadband): "+str(len(modes_broadband))+". Length of rpp_seed_per_mode have to be equal to 2 x modulation_depth + 1 ")
                phik = np.zeros(N)
                np.random.seed(rpp_seed_per_mode[mode+m_broadband]) # Meme suite de nombre aleatoire utilisee pour comparer des cas avec meme lame de phase
                phikinit = np.random.rand(N)
                for i in range(0,N):
                    phik[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi
            elif rpp_per_mode=='ISI':
                phik_mode = phik_base.copy()
                delta_t_echelon = rpp_seed_per_mode[0] * 2*pi / (2 * m_broadband * omega_m)
                omega_k = omega * (1. + (mode+mode_offsets[mode+m_broadband]) * omega_m / omega)
                for i in range(0,N):
                    phik_mode[i] += omega_k * i * delta_t_echelon
                phik_mode = phik_mode % (2*pi)
                phik = phik_mode
            else :
                phik = 1*phik
            #fct_amp_By.append(lambda y,imode_tmp=mode,imode_t_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_ampBy(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_amp_Bz.append(lambda y,imode_tmp=mode,imode_t_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_ampBz(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_phase_By.append(lambda y,imode_tmp=mode,imode_t_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_phaseBy(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_phase_Bz.append(lambda y,imode_tmp=mode,imode_t_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_phaseBz(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            fct_amp_By.append(_mk_amp_By(mode, 0, 0, phik))
            fct_amp_Bz.append(_mk_amp_Bz(mode, 0, 0, phik))
            fct_phase_By.append(_mk_phase_By(mode, 0, 0, phik))
            fct_phase_Bz.append(_mk_phase_Bz(mode, 0, 0, phik))
        fct_amp_By = np.array(fct_amp_By)
        fct_amp_Bz = np.array(fct_amp_Bz)
        fct_phase_By = np.array(fct_phase_By)
        fct_phase_Bz = np.array(fct_phase_Bz)
    else :
        for mode_t in modes_trans :
            for mode_l in modes_longi :
                #fct_amp_By.append(lambda y,imode_tmp=0,imode_t_tmp=mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBy(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                #fct_amp_Bz.append(lambda y,imode_tmp=0,imode_t_tmp=mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBz(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                #fct_phase_By.append(lambda y,imode_tmp=0,imode_t_tmp=mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBy(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                #fct_phase_Bz.append(lambda y,imode_tmp=0,imode_t_tmp=mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBz(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                fct_amp_By.append(_mk_amp_By(0, mode_t, mode_l, phik))
                fct_amp_Bz.append(_mk_amp_Bz(0, mode_t, mode_l, phik))
                fct_phase_By.append(_mk_phase_By(0, mode_t, mode_l, phik))
                fct_phase_Bz.append(_mk_phase_Bz(0, mode_t, mode_l, phik))
        fct_amp_By = np.reshape(np.array(fct_amp_By),(2*m_trans+1,2*m_longi+1))
        fct_amp_Bz = np.reshape(np.array(fct_amp_Bz),(2*m_trans+1,2*m_longi+1))
        fct_phase_By = np.reshape(np.array(fct_phase_By),(2*m_trans+1,2*m_longi+1))
        fct_phase_Bz = np.reshape(np.array(fct_phase_Bz),(2*m_trans+1,2*m_longi+1))

    if temporal_smoothing=='Broadband':
        for mode in modes_broadband :
            im = int(mode+m_broadband)
            Laser(
                box_side       = box_side,
                omega          = omega*(1.+(mode+mode_offsets[im])*omega_m/omega),
                # omega          = omega,
                # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                time_envelope  = time_envelope,
                space_envelope = [fct_amp_By[im],fct_amp_Bz[im]],
                phase          = [fct_phase_By[im],fct_phase_Bz[im]],
                delay_phase    = delay_phase
            )
    else :
        if mode2generate_trans != None :
            mode_t = 1.*mode2generate_trans
            if mode2generate_longi != None :
                mode_l = 1.*mode2generate_longi
                im_t = int(mode_t+m_trans)
                im_l = int(mode_l+m_longi)
                Laser(
                    box_side       = box_side,
                    omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                    # omega          = omega,
                    # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                    time_envelope  = time_envelope,
                    space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                    phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                    delay_phase    = delay_phase
                )
            else :
                for mode_l in modes_longi :
                    im_t = int(mode_t+m_trans)
                    im_l = int(mode_l+m_longi)
                    Laser(
                        box_side       = box_side,
                        omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                        # omega          = omega,
                        # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                        time_envelope  = time_envelope,
                        space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                        phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                        delay_phase    = delay_phase
                    )
        else :
            if mode2generate_longi != None :
                mode_l = mode2generate_longi
                for mode_t in modes_trans :
                    im_t = int(mode_t+m_trans)
                    im_l = int(mode_l+m_longi)
                    Laser(
                        box_side       = box_side,
                        omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                        # omega          = omega,
                        # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega)),
                        time_envelope  = time_envelope,
                        space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                        phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                        delay_phase    = delay_phase
                    )
            else :
                for mode_t in modes_trans :
                    for mode_l in modes_longi :
                        im_t = int(mode_t+m_trans)
                        im_l = int(mode_l+m_longi)
                        Laser(
                            box_side       = box_side,
                            omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                            # omega          = omega,
                            # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega)),
                            time_envelope  = time_envelope,
                            space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                            phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                            delay_phase    = delay_phase
                        )

def LaserSmoothingPeriodic2D(box_side="xmin", a0=1., omega=1., focus=None, incidence_angle=0.,polarization_phi=0.,ellipticity=0.,phase_zero=0.,
               Lf=3.00e6,fnumber=8.00,
               N=6,rpp_random_seed=42,
               temporal_smoothing=None,
               omega_m=0.,modulation_depth=0,spectral_profile=lambda w: 1.,frequency_comb=False,mode_locking=False,
               temporal_freq_random_seed=1789,temporal_phi_random_seed=1793,
               rpp_per_mode=False,rpp_seed_per_mode=[42],
               omega_m_trans=0.,modulation_depth_trans=0,mode2generate_trans=None,chirp_profile=tconstant(),
               omega_m_longi=0.,modulation_depth_longi=0,mode2generate_longi=None,
               space_envelope=lambda y:1.,time_envelope=tconstant()):
    '''
    Default values are in code units
    incidence_angle in radian
    a0                     : Maximum of the envelope at focal spot for 1 speckle (i.e. N=40 and no random phase between element, or N=1). Otherwise, for N=40, a = a0/sqrt(N=40) in the simulation box.
    Lf                     : Longueur focale without SSD
    fnumber                : F-number
    N                      : Number of phase plate element
    rpp_random_seed        : Seed in order to have a Random Phase Plate (None is = no random, all element have zero phase-shift),
    temporal_smoothing     : None/'Broadband'/'TSSD'/'LSSD'
    omega_m                : modulation frequency for Broadband Laser
    modulation_depth       : depth 'm' of modulation and frequency bandwith = 2m for Broadband Laser
    frequency_comb         : False/True mode are equally spaced (modulation time) or not (no modulation time)
    mode_locking           : False/True mode have randomly chosen phase or not
    rpp_per_mode           : False/'Stardriver'/'ISI' : Same RPP for each mode / Change the RPP for each mode / Phase delay per mode
    rpp_seed_per_mode      : Seed for RRP or [parameter] for ISI echelon
    omega_m_trans          : modulation frequency for transverse TSSD
    omega_m_longi          : modulation frequency for longitudinal LSSD
    modulation_depth_trans : depth 'm' of modulation and frequency bandwith = 2m for transverse SSD
    modulation_depth_longi : depth 'm' of modulation and frequency bandwith = 2m for longitudinal SSD
    '''
    import numpy as np
    from math import pi, sqrt, cos, sin, tan, fabs
    from cmath import exp,rect,polar
    from scipy.special import erf,jv
    
    global Main

    if temporal_smoothing==None:
        omega_m=0.
        modulation_depth=0
        omega_m_trans=0.
        modulation_depth_trans=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='Broadband':
        omega_m_trans=0.
        modulation_depth_trans=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='TSSD':
        omega_m=0.
        modulation_depth=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='LSSD':
        omega_m=0.
        modulation_depth=0
        omega_m_trans=0.
        modulation_depth_trans=0

    if len(Main)==0:
        raise Exception("LaserSmoothingPeriodic2D profile has been defined before `Main()`") 
        
    k0 = omega
    waist = fnumber*N*(2.00*pi/omega)
    D = Lf/fnumber #taille lame de phase
    d = D/N #taille element lame de phase
    R = sqrt(waist*d/pi)

    x_focus,y_focus = focus[0],focus[1]

    El = (a0*omega/N)/np.sqrt(k0*d**2/(2*Lf*np.pi**2))
    # Polarization and amplitude
    dephasing, amplitudeZ, amplitudeY = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= El * cos(incidence_angle)
    amplitudeZ *= El
    delay_phase = [0., dephasing]

    krpp = np.linspace(-D/2,D/2,N+1)
    phik = np.zeros(N)
    if rpp_random_seed != None :
        np.random.seed(rpp_random_seed) # Meme suite de nombre aleatoire utilisee pour comparer des cas avec meme lame de phase
        phikinit = np.random.rand(N)
        for i in range(0,N):
            phik[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi

    m_broadband = modulation_depth
    m_trans = modulation_depth_trans
    m_longi = modulation_depth_longi
    alpha_t = 2*pi/D
    alpha_x = 1/omega

    modes_trans = range(-m_trans,m_trans+1,1)
    modes_longi = range(-m_longi,m_longi+1,1)
    modes_broadband = range(-m_broadband,m_broadband+1,1)
    
    if temporal_smoothing=='Broadband':
        if frequency_comb :
            mode_offsets = np.zeros(len(modes_broadband))
        else :
            np.random.seed(temporal_freq_random_seed)
            mode_offsets = np.random.uniform(-0.5,0.5,len(modes_broadband))
        if mode_locking :
            phase_w = np.zeros(len(modes_broadband)) 
        else :
            np.random.seed(temporal_phi_random_seed)
            phase_w = 2*pi*np.random.rand(len(modes_broadband))
        
        # Legacy
        # Ebb = np.ones(len(modes_broadband))/np.sqrt(len(modes_broadband))

        if not callable(spectral_profile):
            raise Exception("spectral_profile must be a callable function of omega, e.g. lambda w: 1.")

        # Example 1 for intensity spectrum : Gaussian
        # sigma = 10 * omega_m
        # spectral_profile = lambda w: np.exp(-(w - omega)**2 / (2*sigma**2))
        # Example 2 for intensity spectrum : Lorentzian
        # gamma = 5 * omega_m
        # spectral_profile = lambda w: gamma / ((w - omega)**2 + gamma**2)
        # Default : Flat
        # spectral_profile = lambda w: 1.

        Ebb = np.array([spectral_profile(omega * (1. + (mode + mode_offsets[int(mode+m_broadband)]) * omega_m / omega)) for mode in modes_broadband])
        # Normalization : sum of all spectral intensity line = 1
        Ebb = Ebb / np.sqrt(np.sum(Ebb**2))


    def ERPP(y,imode,imode_t,imode_l,phik) :
        '''
        Formula (24) of "Cross-beam energy transfer between spatially smoothed laser beams" [A. Oudin, A. Debayle, C. Ruyer]
        Spatial envelope definition at x=0 of the simulation domain.
        For a fixed SSD mode. SSD is treated as a Laser() superposition at different frequency.
        '''

        X,Y = transform(0,y,x_focus,y_focus,Lf,incidence_angle)

        Lfw = Lf*(1+alpha_x*imode_l*omega_m_longi)
        # K   = sqrt( fabs( k0/(2*X) - 1/R**2 ) )
        K = sqrt( fabs( k0*(Lfw-X)/(2*X*Lfw) ) )
        sum_erfm = 0+0*1j
        factm    = 0+0*1j

        if (temporal_smoothing == None) & ((imode_t != 0) | (imode_l != 0)):
            raise Exception("Input inconsistency : No temporal smoothing selected but non-zero 'modulation depth'")

        factm = exp(-1j*pi*0.25)*sqrt(k0*d*d/(2*pi*pi*Lfw))
        for n in range (0,N):
            sum_erfm += exp(1j*phik[n]-1j*k0/Lfw*(Y-imode_t*alpha_t*X/k0)*(krpp[n+1]+krpp[n])/2)

        if temporal_smoothing==None:
            Einit = sum_erfm*factm*exp(1j*k0*X)#*exp(1j*k0*X*imode_l*omega_m_longi/k0)*exp(1j*k0*X*imode_t*omega_m_trans/k0)
        elif (temporal_smoothing=='TSSD') | (temporal_smoothing=='LSSD'):
            Einit = jv(imode_t,m_trans)*jv(imode_l,m_longi)*sum_erfm*factm*exp(1j*k0*X)*exp(1j*k0*X*imode_l*omega_m_longi/k0)*exp(1j*k0*X*imode_t*omega_m_trans/k0)
        elif temporal_smoothing=='Broadband':
            Einit = Ebb[imode]*sum_erfm*factm*exp(1j*k0*X)*exp(1j*phase_w[imode])*exp(1j*k0*X*imode*omega_m/k0)
        else :
            raise Exception("Temporal_smoothing method not implemented yet")

        Amp,Phase = polar(Einit)
        return Amp,Phase

    def ERPP_ampBz(y,imode_,imode_t_,imode_l_,phik_) :
        return amplitudeZ*space_envelope(y)*ERPP(y,imode=imode_,imode_t=imode_t_,imode_l=imode_l_,phik=phik_)[0]
    def ERPP_ampBy(y,imode_,imode_t_,imode_l_,phik_) :
        return amplitudeY*space_envelope(y)*ERPP(y,imode=imode_,imode_t=imode_t_,imode_l=imode_l_,phik=phik_)[0]
    def ERPP_phaseBz(y,imode_,imode_t_,imode_l_,phik_) :
        return ERPP(y,imode=imode_,imode_t=imode_t_,imode_l=imode_l_,phik=phik_)[1]-phase_zero+delay_phase[0]
    def ERPP_phaseBy(y,imode_,imode_t_,imode_l_,phik_) :
        return ERPP(y,imode=imode_,imode_t=imode_t_,imode_l=imode_l_,phik=phik_)[1]-phase_zero+delay_phase[1]

    # Encapsulated function to avoid warning
    def _mk_amp_By(im, it, il, pk):
        return lambda y: ERPP_ampBy(y, imode_=im, imode_t_=it, imode_l_=il, phik_=pk)
    def _mk_amp_Bz(im, it, il, pk):
        return lambda y: ERPP_ampBz(y, imode_=im, imode_t_=it, imode_l_=il, phik_=pk)
    def _mk_phase_By(im, it, il, pk):
        return lambda y: ERPP_phaseBy(y, imode_=im, imode_t_=it, imode_l_=il, phik_=pk)
    def _mk_phase_Bz(im, it, il, pk):
        return lambda y: ERPP_phaseBz(y, imode_=im, imode_t_=it, imode_l_=il, phik_=pk)

    fct_amp_By = []
    fct_amp_Bz = []
    fct_phase_By = []
    fct_phase_Bz = []

    if temporal_smoothing=='Broadband':
        phik_base = phik.copy()
        for mode in modes_broadband :
            if rpp_per_mode=='Stardriver':
                if len(rpp_seed_per_mode)!=len(modes_broadband):
                    raise Exception("len(rpp_seed_per_mode): "+str(len(rpp_seed_per_mode))+". len(modes_broadband): "+str(len(modes_broadband))+". Length of rpp_seed_per_mode have to be equal to 2 x modulation_depth + 1 ")
                phik = np.zeros(N)
                np.random.seed(rpp_seed_per_mode[mode+m_broadband]) # Meme suite de nombre aleatoire utilisee pour comparer des cas avec meme lame de phase
                phikinit = np.random.rand(N)
                for i in range(0,N):
                    phik[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi
            elif rpp_per_mode=='ISI':
                phik_mode = phik_base.copy()
                delta_t_echelon = rpp_seed_per_mode[0] * 2*pi / (2 * m_broadband * omega_m)
                omega_k = omega * (1. + (mode+mode_offsets[mode+m_broadband]) * omega_m / omega)
                for i in range(0,N):
                    phik_mode[i] += omega_k * i * delta_t_echelon
                phik_mode = phik_mode % (2*pi)
                phik = phik_mode
            else :
                phik = 1*phik
            #fct_amp_By.append(lambda y,imode_tmp=mode,imode_t_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_ampBy(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_amp_Bz.append(lambda y,imode_tmp=mode,imode_t_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_ampBz(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_phase_By.append(lambda y,imode_tmp=mode,imode_t_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_phaseBy(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_phase_Bz.append(lambda y,imode_tmp=mode,imode_t_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_phaseBz(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            fct_amp_By.append(_mk_amp_By(mode, 0, 0, phik))
            fct_amp_Bz.append(_mk_amp_Bz(mode, 0, 0, phik))
            fct_phase_By.append(_mk_phase_By(mode, 0, 0, phik))
            fct_phase_Bz.append(_mk_phase_Bz(mode, 0, 0, phik))
        fct_amp_By = np.array(fct_amp_By)
        fct_amp_Bz = np.array(fct_amp_Bz)
        fct_phase_By = np.array(fct_phase_By)
        fct_phase_Bz = np.array(fct_phase_Bz)
    else :
        for mode_t in modes_trans :
            for mode_l in modes_longi :
                #fct_amp_By.append(lambda y,imode_tmp=0,imode_t_tmp=mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBy(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                #fct_amp_Bz.append(lambda y,imode_tmp=0,imode_t_tmp=mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBz(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                #fct_phase_By.append(lambda y,imode_tmp=0,imode_t_tmp=mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBy(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                #fct_phase_Bz.append(lambda y,imode_tmp=0,imode_t_tmp=mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBz(y,imode_=imode_tmp,imode_t_=imode_t_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                fct_amp_By.append(_mk_amp_By(0, mode_t, mode_l, phik))
                fct_amp_Bz.append(_mk_amp_Bz(0, mode_t, mode_l, phik))
                fct_phase_By.append(_mk_phase_By(0, mode_t, mode_l, phik))
                fct_phase_Bz.append(_mk_phase_Bz(0, mode_t, mode_l, phik))
        fct_amp_By = np.reshape(np.array(fct_amp_By),(2*m_trans+1,2*m_longi+1))
        fct_amp_Bz = np.reshape(np.array(fct_amp_Bz),(2*m_trans+1,2*m_longi+1))
        fct_phase_By = np.reshape(np.array(fct_phase_By),(2*m_trans+1,2*m_longi+1))
        fct_phase_Bz = np.reshape(np.array(fct_phase_Bz),(2*m_trans+1,2*m_longi+1))

    if temporal_smoothing=='Broadband':
        for mode in modes_broadband :
            im = int(mode+m_broadband)
            Laser(
                box_side       = box_side,
                omega          = omega*(1.+(mode+mode_offsets[im])*omega_m/omega),
                # omega          = omega,
                # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                time_envelope  = time_envelope,
                space_envelope = [fct_amp_By[im],fct_amp_Bz[im]],
                phase          = [fct_phase_By[im],fct_phase_Bz[im]],
                delay_phase    = delay_phase
            )
    else :
        if mode2generate_trans != None :
            mode_t = 1.*mode2generate_trans
            if mode2generate_longi != None :
                mode_l = 1.*mode2generate_longi
                im_t = int(mode_t+m_trans)
                im_l = int(mode_l+m_longi)
                Laser(
                    box_side       = box_side,
                    omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                    # omega          = omega,
                    # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                    time_envelope  = time_envelope,
                    space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                    phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                    delay_phase    = delay_phase
                )
            else :
                for mode_l in modes_longi :
                    im_t = int(mode_t+m_trans)
                    im_l = int(mode_l+m_longi)
                    Laser(
                        box_side       = box_side,
                        omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                        # omega          = omega,
                        # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                        time_envelope  = time_envelope,
                        space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                        phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                        delay_phase    = delay_phase
                    )
        else :
            if mode2generate_longi != None :
                mode_l = mode2generate_longi
                for mode_t in modes_trans :
                    im_t = int(mode_t+m_trans)
                    im_l = int(mode_l+m_longi)
                    Laser(
                        box_side       = box_side,
                        omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                        # omega          = omega,
                        # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega)),
                        time_envelope  = time_envelope,
                        space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                        phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                        delay_phase    = delay_phase
                    )
            else :
                for mode_t in modes_trans :
                    for mode_l in modes_longi :
                        im_t = int(mode_t+m_trans)
                        im_l = int(mode_l+m_longi)
                        Laser(
                            box_side       = box_side,
                            omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                            # omega          = omega,
                            # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega)),
                            time_envelope  = time_envelope,
                            space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                            phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                            delay_phase    = delay_phase
                        )

def LaserEnvelopeGaussian2D( a0=1., omega=1., focus=None, waist=3., time_envelope=tconstant(),
        envelope_solver = "explicit",box_side = "inside",Envelope_boundary_conditions = [["reflective"]],
        polarization_phi = 0.,ellipticity = 0.):
    import numpy as np
    assert box_side in ("xmin", "inside"), "LaserEnvelopeGaussian2D: box_side must be either 'inside' or 'xmin'."
    assert len(focus)==2, "LaserEnvelopeGaussian2D: focus must be a list of length 2."

    def gaussian_beam2D(x,y):
        polarization_amplitude_factor = 1/np.sqrt(1.+ellipticity**2)
        Zr = omega * waist**2/2.
        w  = np.sqrt(1./(1.+   ( (x-focus[0])/Zr  )**2 ) )
        coeff = omega * (x-focus[0]) * w**2 / (2.*Zr**2)
        phase = coeff * ( (y-focus[1])**2 )
        exponential_with_total_phase = np.exp(1j*(phase-np.arctan( (x-focus[0])/Zr )))
        invWaist2 = (w/waist)**2
        spatial_amplitude = a0 *polarization_amplitude_factor * np.sqrt(w) * np.exp( -invWaist2*(y-focus[1])**2)
        return spatial_amplitude * exponential_with_total_phase
        
    if (box_side=="inside"):
        def envelope_profile(x,y,t):
            return gaussian_beam2D(x,y)*(time_envelope(t))
    else: # box_side = "xmin"
        def envelope_profile(y,t):
            return gaussian_beam2D(0,y)*(time_envelope(t))

    # Create Laser Envelope
    LaserEnvelope(
        omega                        = omega,
        envelope_profile             = envelope_profile,
        envelope_solver              = envelope_solver,
        box_side      = box_side,
        Envelope_boundary_conditions = Envelope_boundary_conditions,
        polarization_phi             = polarization_phi,
        ellipticity                  = ellipticity
    )

def LaserEnvelopeSquareFlattenedGaussian2D( a0=1., omega=1., focus=None, waist=3., order_N=10, time_envelope=tconstant(),
        envelope_solver = "explicit",box_side = "inside",Envelope_boundary_conditions = [["reflective"]],
        polarization_phi = 0.,ellipticity = 0.,flattened_intensity_position="far_from_focus"):
    import numpy as np
    import scipy.special as sp
    assert len(focus)==2, "LaserEnvelopeSquareFlattenedGaussian2D: focus must be a list of length 2."
    assert box_side in ("xmin", "inside"), "LaserEnvelopeSquareFlattenedGaussian2D: box_side must be either 'inside' or 'xmin'."
    assert isinstance(order_N, int), "LaserEnvelopeSquareFlattenedGaussian2D: order_N must be an integer."
    assert (
            flattened_intensity_position == "far_from_focus"
            or flattened_intensity_position == "at_focus"
           ), (
           "LaserEnvelopeSquareFlattenedGaussian2D: flattened_intensity_position must be either 'at_focus' or 'far_from_focus'."
           )

    # Effective waist
    waist_corrected = (
                       waist * np.sqrt(order_N + 1) if flattened_intensity_position == "far_from_focus"
                       else waist / np.sqrt(order_N + 1)
                       )

    # Effective Rayleigh length, normalized
    x_R  = omega * waist_corrected**2/2.

    # Polarization amplitude factor
    polarization_amplitude_factor = 1/np.sqrt(1.+ellipticity**2)

    # Store the Hermite-Gauss (HG) mode coefficients
    cn = np.zeros(order_N+1)
    for n in range(order_N+1):
        m_values = np.arange(n, order_N+1)
        # computing this in log scale and then using the exponential
        # avoids overflow for high N
        # remember that gamma(n+1)=n!
        log_terms = (
                    -3*m_values*np.log(2.)
                    + sp.gammaln(2*m_values+1)
                    - sp.gammaln(m_values+1)
                    - sp.gammaln(m_values-n+1))
        cn[n] = np.sum(np.exp(log_terms - np.max(log_terms))) \
                    * np.exp(np.max(log_terms) - sp.gammaln(2*n+1))

    # The HG mode coefficients have alternating signs
    # if the flattened profile is far from focus
    if flattened_intensity_position == "far_from_focus":
        cn = cn*(-1.)**np.arange(order_N+1)

    # Normalizing quantity to have a normalized peak before the multiplication by a0
    # This recursive way of computing it avoids the overflow given by a brute force calculation
    # of the factorial
    def S_N(order_N):
        S = 0.0
        k = 1.0  # k_0 = 1
        for m in range(0, order_N+1):
            S += k
            # update a -> a_{m+1}
            k *= (2*m + 1) / (2*(m + 1))
        return S

    normalization_constant = 1. if (flattened_intensity_position=="at_focus") else S_N(order_N)

    # Recursive definition of the HG modes with even index
    def even_hermite_polynomials(x, order_N):
        # Returns an array of Hermite polynomials with even index using recursion relations
        H_even = np.empty((order_N+1,) + np.shape(x), dtype=float)
        H0 = np.ones_like(x)
        H_even[0] = H0
        if order_N == 0:
            return H_even
        H1   = 2*x
        Hnm2 = H0
        Hnm1 = H1
        even = 1

        for k in range(1, 2*order_N):
            Hn = 2*x*Hnm1 - 2*k*Hnm2
            Hnm2 = Hnm1
            Hnm1 = Hn
            if (k+1) % 2 == 0:
                H_even[even] = Hn
                even += 1

        return H_even

    # Square flattened Gauss definition in 2D Cartesian geometry
    def rectangular_flattened_Gaussian_beam2D(x,y):
        # x and y can be numbers or arrays: they are treated as arrays (at least 1 element)
        # so that the mask below always works, and the result is given back with the shape of the inputs
        input_shape      = np.broadcast(x, y).shape
        x, y             = np.broadcast_arrays(np.atleast_1d(np.asarray(x, dtype=float)),
                                               np.atleast_1d(np.asarray(y, dtype=float)))
        # HG mode waist at x
        w                = waist_corrected * np.sqrt(1 + ((x-focus[0]) /x_R)**2)
        # HG mode Gouy phase argument at x, to multiply by the the mode factor
        Gouy_phase_arg   = np.arctan2((x-focus[0]),x_R)
        # HG mode curved wavefront at x
        one_ov_R         = (x - focus[0]) / ((x - focus[0])**2 + x_R**2)
        curved_phase_y   = np.exp(1j * omega * (y-focus[1])**2 * one_ov_R / 2 )
        # HG mode exponential decay
        exp_along_y      = np.exp(-(y-focus[1])**2 / w**2)
        # Precompute the Hermite polynomials
        mask             = exp_along_y > 0.
        y_scaled         = np.sqrt(2) * (y-focus[1]) / w
        H = np.zeros((order_N+1,) + y.shape, dtype=float)
        if np.any(mask):
            # Only evaluate Hermite polynomials where the Gaussian has not underflown to zero
            H[:, mask]   = even_hermite_polynomials(y_scaled[mask], order_N)
            # Convert the nan to zero, that can happen only when the exponential is ~0
            H            = np.nan_to_num(H,nan=0.0,posinf=0.0,neginf=0.0)
        # Sum the HG modes parts that change for each mode
        HG_field_along_y = np.zeros_like(y,dtype=complex)
        for n in range(0, order_N+1):
            HG_field_along_y += cn[n] * H[n] * np.exp(-1j*(2*n+1/2.)*Gouy_phase_arg)
        # Multiply by the part in common for all modes
        HG_field_along_y = HG_field_along_y * exp_along_y * curved_phase_y * np.sqrt(waist_corrected/w)

        return (a0*polarization_amplitude_factor*HG_field_along_y/normalization_constant).reshape(input_shape)[()]

    # Return the complex envelope, including the temporal envelope
    if (box_side=="inside"):
        def envelope_profile(x,y,t):
            return rectangular_flattened_Gaussian_beam2D(x,y)*(time_envelope(t))
    else:  # box_side = "xmin"
        # At xmin, the transverse part is multiplied by the time profile.
        # To avoid recalculating the transverse part at each timestep,
        # a dictionary is created to store previously computed values of the transverse profile.
        # If a new y coordinate is encountered, it is added to the dictionary with the
        # corresponding value of the transverse profile.
        # This makes the laser injection quicker, especially for high order_N.
        spatial_envelope_at_xmin = {}
        def envelope_profile(y,t):
            if np.ndim(y) > 0:
                # call with arrays: no caching
                return rectangular_flattened_Gaussian_beam2D(0.,y)*(time_envelope(t))
            if y not in spatial_envelope_at_xmin:
                # first time this y is met: compute it and store it
                spatial_envelope_at_xmin[y] = rectangular_flattened_Gaussian_beam2D(0.,y)
            return spatial_envelope_at_xmin[y]*(time_envelope(t))

    # Create Laser Envelope
    LaserEnvelope(
        omega                        = omega,
        envelope_profile             = envelope_profile,
        envelope_solver              = envelope_solver,
        box_side                     = box_side,
        Envelope_boundary_conditions = Envelope_boundary_conditions,
        polarization_phi             = polarization_phi,
        ellipticity                  = ellipticity
    )


def LaserGaussian3D( box_side="xmin", a0=1., omega=1., focus=None, waist=3., incidence_angle=[0.,0.],
        polarization_phi=0., ellipticity=0., time_envelope=tconstant(), phase_offset=0.):
    from math import pi, cos, sin, tan, atan, sqrt, exp
    assert len(focus)==3, "LaserGaussian3D: focus must be a list of length 3."
    global Main
    assert len(Main)==1, "LaserGaussian3D profile has been defined before `Main()`"
    grid_length = Main.grid_length
    # Polarization and amplitude
    [dephasing, amplitudeZ, amplitudeY] = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= a0 * omega
    amplitudeZ *= a0 * omega
    # Injection on ymin/ymax or zmin/zmax
    if box_side[0] == "y":
        focus = [focus[1],focus[0],focus[2]]
        grid_length = [grid_length[1],grid_length[0],grid_length[2]]
        amplitudeY = -amplitudeY
    elif box_side[0] == "z":
        focus = [focus[2],focus[0],focus[1]]
        grid_length = [grid_length[2],grid_length[0],grid_length[1]]
    # Injection on max boundary
    if box_side.endswith("max"):
        focus[0] = grid_length[0] - focus[0]
    # Space and phase envelopes
    Zr = omega * waist**2/2.
    if incidence_angle == [0.,0.]:
        w  = sqrt(1./(1.+(focus[0]/Zr)**2))
        invWaist2 = (w/waist)**2
        coeff = -omega * focus[0] * w**2 / (2.*Zr**2)
        def spatial(y,z):
            return w * exp( -invWaist2*((y-focus[1])**2 + (z-focus[2])**2 )  )
        def phase(y,z):
            return coeff * ( (y-focus[1])**2 + (z-focus[2])**2 )
    else:
        invZr = 1./Zr
        invW  = 1./waist
        alpha = omega * Zr
        cy = cos(incidence_angle[0]); sy = sin(incidence_angle[0])
        cz = cos(incidence_angle[1]); sz = sin(incidence_angle[1])
        cycz = cy*cz; cysz = cy*sz; sycz = sy*cz; sysz = sy*sz
        amplitudeZ = sysz * amplitudeY + cy * amplitudeZ
        amplitudeY *= cz
        def spatial(y,z):
            X = invZr * (-focus[0]*cycz + (y-focus[1])*cysz - (z-focus[2])*sy )
            Y = invW  * ( focus[0]*sz   + (y-focus[1])*cz                     )
            Z = invW  * (-focus[0]*sycz + (y-focus[1])*sysz + (z-focus[2])*cy )
            invW2 = 1./(1.+X**2)
            return sqrt(invW2) * exp(-(Y**2+Z**2)*invW2)
        def phase(y,z):
            X = invZr * (-focus[0]*cycz + (y-focus[1])*cysz - (z-focus[2])*sy )
            Y = invZr * ( focus[0]*sz   + (y-focus[1])*cz                     )
            Z = invZr * (-focus[0]*sycz + (y-focus[1])*sysz + (z-focus[2])*cy )
            return alpha * X*(1.+0.5*(Y**2+Z**2)/(1.+X**2)) - atan(X)
        # Adjust the phase to match that of a laser that could come from another face
        faces = (focus[0],focus[1],focus[2],focus[1]-grid_length[1],focus[2]-grid_length[2])
        denominators = (cycz, cysz, -sy, cysz, -sy)
        distance_to_boundary = min([N/D for N,D in zip(faces,denominators) if D != 0 and N/D > 0])
        phase_offset -= omega * distance_to_boundary - atan(distance_to_boundary/Zr)
    # Create Laser
    Laser(
        box_side       = box_side,
        omega          = omega,
        chirp_profile  = tconstant(),
        time_envelope  = time_envelope,
        space_envelope = [ lambda y,z:amplitudeY*spatial(y,z), lambda y,z:amplitudeZ*spatial(y,z) ],
        phase          = [ lambda y,z:phase(y,z)-phase_offset+dephasing, lambda y,z:phase(y,z)-phase_offset ],
        delay_phase    = [ 0., dephasing ]
    )

def LaserCircularFlattenedGaussian3D( box_side="xmin", a0=1., omega=1., focus=None, waist=3.,incidence_angle=[0.,0.],
        polarization_phi=0., ellipticity=0., time_envelope=tconstant(), phase_offset=0.,order_N=10,flattened_intensity_position="far_from_focus"):
    import numpy as np
    import scipy.special as sp
    global Main
    assert len(Main)==1, "LaserCircularFlattenedGaussian3D profile has been defined before `Main()`"
    assert len(focus)==3, "LaserCircularFlattenedGaussian3D: focus must be a list of length 3."
    assert len(incidence_angle)==2, "LaserCircularFlattenedGaussian3D: incidence_angle must be a list of length 2."
    assert isinstance(order_N, int), "LaserCircularFlattenedGaussian3D: order_N must be an integer."
    assert flattened_intensity_position in ("far_from_focus", "at_focus"), (
    "LaserCircularFlattenedGaussian3D: flattened_intensity_position must be either 'at_focus' or 'far_from_focus'.")

    # Polarization and amplitude
    [dephasing, amplitudeZ, amplitudeY] = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= a0 * omega
    amplitudeZ *= a0 * omega
    delay_phase = [ 0., dephasing ]

    # Work in a frame where the laser always enters from "xmin":
    # first coordinate = normal to the injection boundary, the other two = along the boundary
    # (same convention as LaserGaussian3D). A copy is made so the user's list is not modified.
    focus       = list(focus)
    grid_length = list(Main.grid_length)
    # Injection on ymin/ymax or zmin/zmax
    if box_side[0] == "y":
        focus       = [focus[1],focus[0],focus[2]]
        grid_length = [grid_length[1],grid_length[0],grid_length[2]]
        amplitudeY  = -amplitudeY
    elif box_side[0] == "z":
        focus       = [focus[2],focus[0],focus[1]]
        grid_length = [grid_length[2],grid_length[0],grid_length[1]]
    # Injection on max boundary
    if box_side.endswith("max"):
        focus[0]    = grid_length[0] - focus[0]

    # Beam frame (same rotation as LaserGaussian3D), unit vectors expressed in the box frame:
    # propagation         e_longitudinal = ( cos_y*cos_z, cos_y*sin_z, -sin_y )
    # first transverse    e_transverse_1 = (      -sin_z,       cos_z,     0. )
    # second transverse   e_transverse_2 = ( sin_y*cos_z, sin_y*sin_z,  cos_y )
    # Only the components of the magnetic field tangential to the boundary (box y and z) are injected.
    no_incidence_angle = (list(incidence_angle) == [0.,0.])
    cos_y              = np.cos(incidence_angle[0])
    sin_y              = np.sin(incidence_angle[0])
    cos_z              = np.cos(incidence_angle[1])
    sin_z              = np.sin(incidence_angle[1])
    cos_y_cos_z        = cos_y*cos_z
    cos_y_sin_z        = cos_y*sin_z
    sin_y_cos_z        = sin_y*cos_z
    sin_y_sin_z        = sin_y*sin_z

    # Projection on the boundary identical to LaserGaussian3D
    complex_amplitude_By = cos_z*amplitudeY                           * np.exp(1j*delay_phase[1])
    complex_amplitude_Bz = (sin_y_sin_z*amplitudeY + cos_y*amplitudeZ) * np.exp(1j*delay_phase[0])

    # Distance, along the beam axis, from the point where the axis crosses the boundary of
    # the box to the focus. It defines the reference point where the carrier phase and
    # the time envelope are not shifted (as in LaserGaussian3D).
    # For incidence_angle=[0.,0.] this point is (0, focus[1], focus[2]) and the profile is identical to the
    # previous xmin-only implementation.
    if no_incidence_angle:
        distance_to_boundary = focus[0]
    else:
        faces                = (focus[0], focus[1], focus[2], focus[1]-grid_length[1], focus[2]-grid_length[2])
        denominators         = (cos_y_cos_z, cos_y_sin_z, -sin_y, cos_y_sin_z, -sin_y)
        distance_to_boundary = min([numerator/denominator for numerator,denominator in zip(faces,denominators)
                                    if denominator != 0 and numerator/denominator > 0])
    longitudinal_coordinate_reference = -distance_to_boundary

    # Effective waist
    waist_corrected = (
                       waist * np.sqrt(order_N + 1) if flattened_intensity_position == "far_from_focus"
                       else waist / np.sqrt(order_N + 1)
                       )

    # Effective Rayleigh length, normalized
    x_R  = omega * waist_corrected**2/2.

    # Store the Laguerre-Gauss (LG) mode coefficients
    cn = np.zeros(order_N+1)
    for n in range(order_N+1):
        m_values = np.arange(n, order_N+1)
        cn[n]    = np.sum((1./2)**m_values * sp.binom(m_values,n))

    # The LG mode coefficients have alternating signs
    # if the flattened profile is at focus
    if flattened_intensity_position == "at_focus":
        cn = cn*(-1.)**np.arange(order_N+1)

    # Normalization constant to have a0 as peak field
    normalization_constant = 1. if (flattened_intensity_position=="at_focus") else (order_N+1)

    # Store Laguerre polynomials
    def store_Laguerre_polynomials(x, order_N):
        # Returns an array of Laguerre polynomials using recursion relations
        L = np.empty((order_N+1,) + np.shape(x), dtype=float)
        for n in range(0, order_N+1):
            if n==0:
                L[n] = 1.
            elif n==1:
                L[n] = 1.-x
            else:
                L[n] = (((2*n - 1) - x) * L[n-1] - (n - 1) * L[n-2]) / n
        return L

    # Coordinates of a point (0, y, z) of the injection boundary in the beam frame:
    # longitudinal = along the propagation axis, relative to the focus (negative before focus)
    # radial       = distance from the propagation axis
    def beam_frame_coordinates(y, z):
        longitudinal_coordinate = -focus[0]*cos_y_cos_z + (y-focus[1])*cos_y_sin_z - (z-focus[2])*sin_y
        transverse_coordinate_1 =  focus[0]*sin_z       + (y-focus[1])*cos_z
        transverse_coordinate_2 = -focus[0]*sin_y_cos_z + (y-focus[1])*sin_y_sin_z + (z-focus[2])*cos_y
        radial_coordinate       = np.sqrt(transverse_coordinate_1**2 + transverse_coordinate_2**2)
        return longitudinal_coordinate, radial_coordinate

    # Circular flattened Gauss definition in the beam frame
    def circular_flattened_Gaussian_beam3D(longitudinal_coordinate, radial_coordinate):
        # the coordinates can be numbers or arrays: they are treated as arrays (at least 1 element)
        # so that the mask below always works, and the result is given back with the shape of the inputs
        input_shape      = np.broadcast(longitudinal_coordinate, radial_coordinate).shape
        longitudinal_coordinate, radial_coordinate = np.broadcast_arrays(
                                                     np.atleast_1d(np.asarray(longitudinal_coordinate, dtype=float)),
                                                     np.atleast_1d(np.asarray(np.abs(radial_coordinate), dtype=float)))
        # LG mode waist
        w                = waist_corrected * np.sqrt(1 + (longitudinal_coordinate/x_R)**2)
        # LG mode Gouy phase argument, to multiply by the the mode factor
        Gouy_phase_arg   = np.arctan2(longitudinal_coordinate, x_R)
        # LG mode curved wavefront
        one_ov_R         = longitudinal_coordinate / (longitudinal_coordinate**2 + x_R**2)
        curved_phase_r   = np.exp(1j * omega * radial_coordinate**2 * one_ov_R / 2 )
        # LG mode exponential decay
        exp_along_r      = np.exp(-radial_coordinate**2 / w**2)
        # Precompute the Laguerre polynomials
        mask             = exp_along_r > 0.
        r_sq_scaled      = 2 * radial_coordinate**2 / w**2
        L = np.zeros((order_N+1,) + radial_coordinate.shape, dtype=float)
        if np.any(mask):
            # Only evaluate Laguerre polynomials where the Gaussian has not underflown to zero
            L[:, mask]   = store_Laguerre_polynomials(r_sq_scaled[mask], order_N)
            # Convert the nan to zero, that can happen only when the exponential is ~0
            L            = np.nan_to_num(L,nan=0.0,posinf=0.0,neginf=0.0)
        # Sum the LG modes parts that change for each mode
        LG_field_along_r = np.zeros(radial_coordinate.shape, dtype=complex)
        for n in range(0, order_N+1):
            LG_field_along_r += cn[n] * L[n] * np.exp(-1j*(2*n+1.)*Gouy_phase_arg)
        # Multiply by the part in common for all modes
        LG_field_along_r = LG_field_along_r * exp_along_r * curved_phase_r * (waist_corrected/w)

        return (LG_field_along_r/normalization_constant).reshape(input_shape)[()]

    # On the injection boundary, the transverse part of the field is multiplied by the time profile
    # and by the carrier, both evaluated at the retarded time of each point of the boundary.
    # Neither the transverse part nor the delay of each point change in time:
    # to avoid recalculating them at each timestep,
    # a dictionary is created to store previously computed values of the transverse profile and of the delay.
    # If a new (y,z) pair of coordinates is encountered, it is added to the dictionary with the
    # corresponding values of the transverse profile and of the delay.
    # By and Bz are computed on different grids (primal and dual):
    # their (y,z) coordinates are simply different entries of the dictionary.
    # This makes the laser injection quicker, especially for high order_N.
    spatial_field_and_delay_on_boundary = {}
    def spatial_field_and_delay(y, z):
        longitudinal_coordinate, radial_coordinate = beam_frame_coordinates(np.asarray(y, dtype=float),
                                                                            np.asarray(z, dtype=float))
        spatial_field = circular_flattened_Gaussian_beam3D(longitudinal_coordinate, radial_coordinate)
        delay         = longitudinal_coordinate - longitudinal_coordinate_reference
        return spatial_field, delay

    # Complex field on the injection boundary.
    # A point of the boundary further along the propagation axis than the reference point
    # (positive delay) is reached later by the pulse: both the carrier and the time envelope
    # are retarded, so the pulse front stays perpendicular to the propagation direction.
    # For incidence_angle=[0.,0.] the delay is zero everywhere on the boundary.
    def complex_field_on_boundary(y, z, t):
        if np.ndim(y) > 0 or np.ndim(z) > 0:
            # call with arrays: no caching
            spatial_field, delay = spatial_field_and_delay(y, z)
        else:
            if (y,z) not in spatial_field_and_delay_on_boundary:
                # first time this (y,z) pair is met: compute the transverse part and the delay and store them
                spatial_field_and_delay_on_boundary[(y,z)] = spatial_field_and_delay(y, z)
            spatial_field, delay = spatial_field_and_delay_on_boundary[(y,z)]
        if no_incidence_angle:
            # no delay along the boundary: time_envelope is called with a scalar, as before
            retarded_time       = t
            time_envelope_value = time_envelope(t)
        else:
            retarded_time       = t - delay
            time_envelope_value = time_envelope(retarded_time)
        return ( spatial_field
                 * time_envelope_value
                 * np.exp(-1j*omega*retarded_time)
                 * np.exp(-1j*phase_offset) )

    # Define the Laser block through space_time_profile
    # (the arguments named y, z are the two coordinates along the injection boundary)
    def By_profile(y,z,t):
        return np.real(complex_amplitude_By*complex_field_on_boundary(y,z,t))
    def Bz_profile(y,z,t):
        return np.real(complex_amplitude_Bz*complex_field_on_boundary(y,z,t))

    Laser(
        box_side           = box_side,
        space_time_profile = [ By_profile, Bz_profile ]
    )

def LaserRectangularFlattenedGaussian3D( box_side="xmin", a0=1., omega=1., focus=None, waist=3.,incidence_angle=[0.,0.],
        polarization_phi=0., ellipticity=0., time_envelope=tconstant(), phase_offset=0.,order_N=10, rectangle_rotation_angle=0.,
        flattened_intensity_position="far_from_focus"):
    import numpy as np
    import scipy.special as sp
    global Main

    # waist and order_N can be given as a number (square beam) or as a list of two values
    # [first side, second side] (rectangular beam)
    # If rectangle_rotation_angle=0, the first side corresponds to the first transverse axis of the beam
    # (the y axis if incidence_angle=[0.,0.])
    waist_of_side   = list(waist)   if isinstance(waist,   (list, tuple)) else [waist,   waist  ]
    order_N_of_side = list(order_N) if isinstance(order_N, (list, tuple)) else [order_N, order_N]

    assert len(Main)==1, "LaserRectangularFlattenedGaussian3D profile has been defined before `Main()`"
    assert len(focus)==3, "LaserRectangularFlattenedGaussian3D: focus must be a list of length 3."
    assert len(incidence_angle)==2, "LaserRectangularFlattenedGaussian3D: incidence_angle must be a list of length 2."
    assert len(waist_of_side)==2, "LaserRectangularFlattenedGaussian3D: waist must be a number or a list of length 2."
    assert len(order_N_of_side)==2, "LaserRectangularFlattenedGaussian3D: order_N must be an integer or a list of 2 integers."
    assert all(isinstance(order_N_side, int) for order_N_side in order_N_of_side), (
    "LaserRectangularFlattenedGaussian3D: order_N must be an integer or a list of 2 integers.")
    assert flattened_intensity_position in ("far_from_focus", "at_focus"), (
    "LaserRectangularFlattenedGaussian3D: flattened_intensity_position must be either 'at_focus' or 'far_from_focus'.")

    # Polarization and amplitude
    [dephasing, amplitudeZ, amplitudeY] = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= a0 * omega
    amplitudeZ *= a0 * omega
    delay_phase = [ 0., dephasing ]

    # Work in a frame where the laser always enters from "xmin":
    # first coordinate = normal to the injection boundary, the other two = along the boundary
    # (same convention as LaserGaussian3D). A copy is made so the user's list is not modified.
    focus       = list(focus)
    grid_length = list(Main.grid_length)
    # Injection on ymin/ymax or zmin/zmax
    if box_side[0] == "y":
        focus       = [focus[1],focus[0],focus[2]]
        grid_length = [grid_length[1],grid_length[0],grid_length[2]]
        amplitudeY  = -amplitudeY
    elif box_side[0] == "z":
        focus       = [focus[2],focus[0],focus[1]]
        grid_length = [grid_length[2],grid_length[0],grid_length[1]]
    # Injection on max boundary
    if box_side.endswith("max"):
        focus[0]    = grid_length[0] - focus[0]

    # Beam frame (same rotation as LaserGaussian3D), unit vectors expressed in the box frame:
    # propagation         e_longitudinal = ( cos_y*cos_z, cos_y*sin_z, -sin_y )
    # first transverse    e_transverse_1 = (      -sin_z,       cos_z,     0. )
    # second transverse   e_transverse_2 = ( sin_y*cos_z, sin_y*sin_z,  cos_y )
    # Only the components of the magnetic field tangential to the boundary (box y and z) are injected.
    no_incidence_angle = (list(incidence_angle) == [0.,0.])
    cos_y              = np.cos(incidence_angle[0])
    sin_y              = np.sin(incidence_angle[0])
    cos_z              = np.cos(incidence_angle[1])
    sin_z              = np.sin(incidence_angle[1])
    cos_y_cos_z        = cos_y*cos_z
    cos_y_sin_z        = cos_y*sin_z
    sin_y_cos_z        = sin_y*cos_z
    sin_y_sin_z        = sin_y*sin_z

    # Projection on the boundary identical to LaserGaussian3D
    complex_amplitude_By = cos_z*amplitudeY                           * np.exp(1j*delay_phase[1])
    complex_amplitude_Bz = (sin_y_sin_z*amplitudeY + cos_y*amplitudeZ) * np.exp(1j*delay_phase[0])

    # Orientation of the rectangle in the plane transverse to the propagation:
    # rectangle_rotation_angle is the angle between the first side of the rectangle and e_transverse_1,
    # measured towards e_transverse_2, as polarization_phi. The angle between the polarization and the first side
    # of the rectangle is polarization_phi - rectangle_rotation_angle.
    cos_rotation = np.cos(rectangle_rotation_angle)
    sin_rotation = np.sin(rectangle_rotation_angle)

    # Distance, along the beam axis, from the point where the axis crosses the boundary of
    # the box to the focus. It defines the reference point where the carrier phase and
    # the time envelope are not shifted (as in LaserGaussian3D).
    # For incidence_angle=[0.,0.] this point is (0, focus[1], focus[2]).
    if no_incidence_angle:
        distance_to_boundary = focus[0]
    else:
        faces                = (focus[0], focus[1], focus[2], focus[1]-grid_length[1], focus[2]-grid_length[2])
        denominators         = (cos_y_cos_z, cos_y_sin_z, -sin_y, cos_y_sin_z, -sin_y)
        distance_to_boundary = min([numerator/denominator for numerator,denominator in zip(faces,denominators)
                                    if denominator != 0 and numerator/denominator > 0])
    longitudinal_coordinate_reference = -distance_to_boundary

    # Normalizing quantity to have a normalized peak field before the multiplication by a0
    # This recursive way of computing it avoids the overflow given by a brute force calculation
    # of the factorial
    def S_N(order_N):
        S = 0.0
        k = 1.0  # k_0 = 1
        for m in range(0, order_N+1):
            S += k
            # update a -> a_{m+1}
            k *= (2*m + 1) / (2*(m + 1))
        return S

    # Parameters of the flattened Gaussian profile along one side of the rectangle
    def parameters_of_side(waist, order_N):
        # Effective waist
        waist_corrected = (
                           waist * np.sqrt(order_N + 1) if flattened_intensity_position == "far_from_focus"
                           else waist / np.sqrt(order_N + 1)
                           )
        # Effective Rayleigh length, normalized
        x_R             = omega * waist_corrected**2/2.
        # Store the Hermite-Gauss (HG) mode coefficients
        cn = np.zeros(order_N+1)
        for n in range(order_N+1):
            m_values = np.arange(n, order_N+1)
            # computing this in log scale and then using the exponential
            # avoids overflow for high order_N
            # remember that gamma(n+1)=n!
            log_terms = (
                        -3*m_values*np.log(2.)
                        + sp.gammaln(2*m_values+1)
                        - sp.gammaln(m_values+1)
                        - sp.gammaln(m_values-n+1))
            cn[n] = np.sum(np.exp(log_terms - np.max(log_terms))) \
                        * np.exp(np.max(log_terms) - sp.gammaln(2*n+1))
        # The HG mode coefficients have alternating signs
        # if the flattened profile is far from focus
        if flattened_intensity_position == "far_from_focus":
            cn = cn*(-1.)**np.arange(order_N+1)
        normalization_constant = 1. if (flattened_intensity_position=="at_focus") else S_N(order_N)
        return order_N, waist_corrected, x_R, cn, normalization_constant

    first_side  = parameters_of_side(waist_of_side[0], order_N_of_side[0])
    second_side = parameters_of_side(waist_of_side[1], order_N_of_side[1])

    # Recursive definition of the HG modes with even index
    def even_hermite_polynomials(x, order_N):
        # Returns an array of Hermite polynomials with even index using recursion relations
        H_even = np.empty((order_N+1,) + np.shape(x), dtype=float)
        H0 = np.ones_like(x)
        H_even[0] = H0
        if order_N == 0:
            return H_even
        H1   = 2*x
        Hnm2 = H0
        Hnm1 = H1
        even = 1

        for k in range(1, 2*order_N):
            Hn = 2*x*Hnm1 - 2*k*Hnm2
            Hnm2 = Hnm1
            Hnm1 = Hn
            if (k+1) % 2 == 0:
                H_even[even] = Hn
                even += 1

        return H_even

    # Coordinates of a point (0, y, z) of the injection boundary in the beam frame:
    # longitudinal = along the propagation axis, relative to the focus (negative before focus)
    # transverse_1, transverse_2 = along e_transverse_1 and e_transverse_2, from the propagation axis
    def beam_frame_coordinates(y, z):
        longitudinal_coordinate = -focus[0]*cos_y_cos_z + (y-focus[1])*cos_y_sin_z - (z-focus[2])*sin_y
        transverse_coordinate_1 =  focus[0]*sin_z       + (y-focus[1])*cos_z
        transverse_coordinate_2 = -focus[0]*sin_y_cos_z + (y-focus[1])*sin_y_sin_z + (z-focus[2])*cos_y
        return longitudinal_coordinate, transverse_coordinate_1, transverse_coordinate_2

    # Flattened Gaussian profile along one side of the rectangle (a sum of HG modes with even index), in the beam frame.
    # Each side contributes half of the Gouy phase of the mode and a factor sqrt(waist_corrected/w),
    # so that their product is the field of a 3D beam.
    def flattened_Gaussian_along_side(longitudinal_coordinate, transverse_coordinate, parameters):
        order_N, waist_corrected, x_R, cn, normalization_constant = parameters
        # HG mode waist
        w                = waist_corrected * np.sqrt(1 + (longitudinal_coordinate/x_R)**2)
        # HG mode Gouy phase argument, to multiply by the the mode factor
        Gouy_phase_arg   = np.arctan2(longitudinal_coordinate, x_R)
        # HG mode curved wavefront
        one_ov_R         = longitudinal_coordinate / (longitudinal_coordinate**2 + x_R**2)
        curved_phase     = np.exp(1j * omega * transverse_coordinate**2 * one_ov_R / 2 )
        # HG mode exponential decay
        exp_transverse   = np.exp(-transverse_coordinate**2 / w**2)
        # Precompute the Hermite polynomials
        mask             = exp_transverse > 0.
        scaled_transverse_coordinate = np.sqrt(2) * transverse_coordinate / w
        H = np.zeros((order_N+1,) + transverse_coordinate.shape, dtype=float)
        if np.any(mask):
            # Only evaluate Hermite polynomials where the Gaussian has not underflown to zero
            H[:, mask]   = even_hermite_polynomials(scaled_transverse_coordinate[mask], order_N)
            # Convert the nan to zero, that can happen only when the exponential is ~0
            H            = np.nan_to_num(H,nan=0.0,posinf=0.0,neginf=0.0)
        # Sum the HG modes parts that change for each mode
        HG_field_along_side = np.zeros(transverse_coordinate.shape, dtype=complex)
        for n in range(0, order_N+1):
            HG_field_along_side += cn[n] * H[n] * np.exp(-1j*(2*n+1/2.)*Gouy_phase_arg)
        # Multiply by the part in common for all modes
        HG_field_along_side = HG_field_along_side * exp_transverse * curved_phase * np.sqrt(waist_corrected/w)

        return HG_field_along_side/normalization_constant

    # Rectangular flattened Gauss definition in the beam frame
    def rectangular_flattened_Gaussian_beam3D(longitudinal_coordinate, transverse_coordinate_1, transverse_coordinate_2):
        # the coordinates can be numbers or arrays: they are treated as arrays (at least 1 element)
        # so that the mask always works, and the result is given back with the shape of the inputs
        input_shape      = np.broadcast(longitudinal_coordinate, transverse_coordinate_1, transverse_coordinate_2).shape
        longitudinal_coordinate, transverse_coordinate_1, transverse_coordinate_2 = np.broadcast_arrays(
                                                     np.atleast_1d(np.asarray(longitudinal_coordinate, dtype=float)),
                                                     np.atleast_1d(np.asarray(transverse_coordinate_1, dtype=float)),
                                                     np.atleast_1d(np.asarray(transverse_coordinate_2, dtype=float)))
        # Coordinates along the two sides of the rectangle, from the propagation axis
        coordinate_along_first_side  =  cos_rotation*transverse_coordinate_1 + sin_rotation*transverse_coordinate_2
        coordinate_along_second_side = -sin_rotation*transverse_coordinate_1 + cos_rotation*transverse_coordinate_2
        # The field is the product of the flattened Gaussian profiles along the two sides
        field = ( flattened_Gaussian_along_side(longitudinal_coordinate, coordinate_along_first_side,  first_side )
                * flattened_Gaussian_along_side(longitudinal_coordinate, coordinate_along_second_side, second_side) )

        return field.reshape(input_shape)[()]

    # On the injection boundary, the transverse part of the field is multiplied by the time profile
    # and by the carrier, both evaluated at the retarded time of each point of the boundary.
    # Neither the transverse part nor the delay of each point change in time:
    # to avoid recalculating them at each timestep,
    # a dictionary is created to store previously computed values of the transverse profile and of the delay.
    # If a new (y,z) pair of coordinates is encountered, it is added to the dictionary with the
    # corresponding values of the transverse profile and of the delay.
    # By and Bz are computed on different grids (primal and dual):
    # their (y,z) coordinates are simply different entries of the dictionary.
    # This makes the laser injection quicker, especially for high order_N.
    spatial_field_and_delay_on_boundary = {}
    def spatial_field_and_delay(y, z):
        longitudinal_coordinate, transverse_coordinate_1, transverse_coordinate_2 = beam_frame_coordinates(
                                                                            np.asarray(y, dtype=float),
                                                                            np.asarray(z, dtype=float))
        spatial_field = rectangular_flattened_Gaussian_beam3D(longitudinal_coordinate, transverse_coordinate_1, transverse_coordinate_2)
        delay         = longitudinal_coordinate - longitudinal_coordinate_reference
        return spatial_field, delay

    # Complex field on the injection boundary.
    # A point of the boundary further along the propagation axis than the reference point
    # (positive delay) is reached later by the pulse: both the carrier and the time envelope
    # are retarded, so the pulse front stays perpendicular to the propagation direction.
    # For incidence_angle=[0.,0.] the delay is zero everywhere on the boundary.
    def complex_field_on_boundary(y, z, t):
        if np.ndim(y) > 0 or np.ndim(z) > 0:
            # call with arrays: no caching
            spatial_field, delay = spatial_field_and_delay(y, z)
        else:
            if (y,z) not in spatial_field_and_delay_on_boundary:
                # first time this (y,z) pair is met: compute the transverse part and the delay and store them
                spatial_field_and_delay_on_boundary[(y,z)] = spatial_field_and_delay(y, z)
            spatial_field, delay = spatial_field_and_delay_on_boundary[(y,z)]
        if no_incidence_angle:
            # no delay along the boundary: time_envelope is called with a scalar
            retarded_time       = t
            time_envelope_value = time_envelope(t)
        else:
            retarded_time       = t - delay
            time_envelope_value = time_envelope(retarded_time)
        return ( spatial_field
                 * time_envelope_value
                 * np.exp(-1j*omega*retarded_time)
                 * np.exp(-1j*phase_offset) )

    # Define the Laser block through space_time_profile
    # (the arguments named y, z are the two coordinates along the injection boundary)
    def By_profile(y,z,t):
        return np.real(complex_amplitude_By*complex_field_on_boundary(y,z,t))
    def Bz_profile(y,z,t):
        return np.real(complex_amplitude_Bz*complex_field_on_boundary(y,z,t))

    Laser(
        box_side           = box_side,
        space_time_profile = [ By_profile, Bz_profile ]
    )

# We will assume in 3D that angle is only in the (x,y) plane
# Transverse SSD along Y or Z in order to have a transverse SSD in the angle plane or perpendicular to the plane

def rotation_3d(x,y,z,ang) :
    '''
    Lineare tranformation: Rotation matrix
    (x,y)->(x',y')
    '''
    from math import cos, sin
    xrot = +cos(ang)*x + sin(ang)*y
    yrot = -sin(ang)*x + cos(ang)*y
    return xrot,yrot,z

def transform_3d(x,y,z,xf,yf,zf,L,ang) :
    '''
    Function to transform coordinate of laser-RPP formula
    x,y : Lab/Simulation box coordinate
    X,Y : Coordinate where X is the propagation axis of the laser, Y is transvers axis
    X,Y are rotated and translated coordinate in order the user define the 'focal spot' xf,yf in box coordinate and the angle of incidence with respect of x-axis of the simulated box
    '''
    from math import cos,sin,tan
    X,Y,Z = rotation_3d(x,y,z,ang)
    X = X+(L-xf/cos(ang))-(yf-tan(ang)*xf)*sin(ang)
    Y = Y-(yf-tan(ang)*xf)*cos(ang)
    Z = Z-zf
    return X,Y,Z

def LaserSmoothing3D(box_side="xmin", a0=1., omega=1., focus=None, incidence_angle=0.,polarization_phi=0.,ellipticity=0.,phase_zero=0.,
               Lf=3.00e6,fnumber=8.00,
               N=[6,6],rpp_random_seed=42,
               temporal_smoothing=None,
               omega_m=0.,modulation_depth=0,spectral_profile=lambda w: 1.,frequency_comb=False,mode_locking=False,
               temporal_freq_random_seed=1789,temporal_phi_random_seed=1793,
               rpp_per_mode=False,rpp_seed_per_mode=[42],
               omega_m_trans=0.,modulation_depth_trans=0,mode2generate_trans=None,direction='y',chirp_profile=tconstant(),
               omega_m_longi=0.,modulation_depth_longi=0,mode2generate_longi=None,
               space_envelope=lambda y,z:1.,time_envelope=tconstant()):
    '''
    Default values are in code units
    incidence_angle in radian ONLY IN (X,Y) PLANE
    a0                     : Maximum of the envelope at focal spot for 1 speckle (i.e. N=40 and no random phase between element, or N=1). Otherwise, for N=40, a = a0/sqrt(N=40) in the simulation box.
    Lf                     : Longueur focale without SSD
    fnumber                : F-number
    N                      : List of number of phase plate element per direction (for Ntot=36, then N=[6,6])
    rpp_random_seed        : Seed in order to have a Random Phase Plate (None is = no random, all element have zero phase-shift),
    temporal_smoothing     : None/'Broadband'/'TSSD'/'LSSD'
    omega_m                : modulation frequency for Broadband Laser
    modulation_depth       : depth 'm' of modulation and frequency bandwith = 2m for Broadband Laser
    frequency_comb         : False/True mode are equally spaced (modulation time) or not (no modulation time)
    mode_locking           : False/True mode have randomly chosen phase or not
    rpp_per_mode           : False/'Stardriver'/'ISI' : Same RPP for each mode / Change the RPP for each mode / Phase delay per mode
    rpp_seed_per_mode      : Seed for RRP or [parameter] for ISI echelon
    omega_m_trans          : modulation frequency for transverse TSSD
    omega_m_longi          : modulation frequency for longitudinal LSSD
    modulation_depth_trans : depth 'm' of modulation and frequency bandwith = 2m for transverse SSD
    modulation_depth_longi : depth 'm' of modulation and frequency bandwith = 2m for longitudinal SSD
    direction              : direction of transverse TSSD : 'y' or 'z'
    '''

    import numpy as np
    from math import pi, sqrt, cos, sin, tan, fabs
    from cmath import exp,rect,polar
    from scipy.special import erf,jv
    
    global Main

    if temporal_smoothing==None:
        omega_m=0.
        modulation_depth=0
        omega_m_trans=0.
        modulation_depth_trans=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='Broadband':
        omega_m_trans=0.
        modulation_depth_trans=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='TSSD':
        omega_m=0.
        modulation_depth=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='LSSD':
        omega_m=0.
        modulation_depth=0
        omega_m_trans=0.
        modulation_depth_trans=0

    if len(Main)==0:
        raise Exception("LaserSmoothing3D profile has been defined before `Main()`") 
        
    k0 = omega
    Ny,Nz = N[0],N[1]
    Ntot = int(Ny*Nz)
    waist_y = fnumber*Ny*(2.00*pi/omega)
    waist_z = fnumber*Nz*(2.00*pi/omega)
    D = Lf/fnumber #taille lame de phase : On fait l'hypothese/le choix ici que l'ouverture du faisceau est identique avant la lame de phase (D et fnumber pareil pour y et z)
    dy = D/Ny #taille element lame de phase y
    dz = D/Nz #taille element lame de phase z
    Ry = sqrt(waist_y*dy/pi)
    Rz = sqrt(waist_z*dz/pi)

    x_focus,y_focus,z_focus = focus[0],focus[1],focus[2]

    El = (a0*omega/Ntot)/np.sqrt(k0*dy**2/(2*Lf*np.pi**2))/np.sqrt(k0*dz**2/(2*Lf*np.pi**2))
    # Polarization and amplitude
    dephasing, amplitudeZ, amplitudeY = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= El * cos(incidence_angle)
    amplitudeZ *= El
    delay_phase = [0., dephasing]

    krpp_y = np.linspace(-D/2,D/2,Ny+1)
    krpp_z = np.linspace(-D/2,D/2,Nz+1)

    #phik_y = np.zeros(Ny)
    #phik_z = np.zeros(Nz)
    #if rpp_random_seed != None :
    #    np.random.seed(rpp_random_seed) # Meme suite de nombre aleatoire utilisee pour comparer des cas avec meme lame de phase
    #    phikinit = np.random.rand(int(Ny+Nz))
    #    for i in range(0,Ny):
    #        phik_y[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi
    #    for i in range(Ny,Ny+Nz):
    #        phik_z[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi

    phik = np.zeros(Ntot)
    if rpp_random_seed != None :
        np.random.seed(rpp_random_seed) # Meme suite de nombre aleatoire utilisee pour comparer des cas avec meme lame de phase
        phikinit = np.random.rand(Ntot)
        for i in range(0,Ntot):
            phik[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi

    m_broadband = modulation_depth
    m_trans = modulation_depth_trans
    m_longi = modulation_depth_longi
    alpha_t = 2*pi/D
    alpha_x = 1/omega

    modes_trans = range(-m_trans,m_trans+1,1)
    modes_longi = range(-m_longi,m_longi+1,1)
    modes_broadband = range(-m_broadband,m_broadband+1,1)
    
    if temporal_smoothing=='Broadband':
        if frequency_comb :
            mode_offsets = np.zeros(len(modes_broadband))
        else :
            np.random.seed(temporal_freq_random_seed)
            mode_offsets = np.random.uniform(-0.5,0.5,len(modes_broadband))
        if mode_locking :
            phase_w = np.zeros(len(modes_broadband)) 
        else :
            np.random.seed(temporal_phi_random_seed)
            phase_w = 2*pi*np.random.rand(len(modes_broadband))
        
        # Legacy
        # Ebb = np.ones(len(modes_broadband))/np.sqrt(len(modes_broadband))

        if not callable(spectral_profile):
            raise Exception("spectral_profile must be a callable function of omega, e.g. lambda w: 1.")

        # Example 1 for intensity spectrum : Gaussian
        # sigma = 10 * omega_m
        # spectral_profile = lambda w: np.exp(-(w - omega)**2 / (2*sigma**2))
        # Example 2 for intensity spectrum : Lorentzian
        # gamma = 5 * omega_m
        # spectral_profile = lambda w: gamma / ((w - omega)**2 + gamma**2)
        # Default : Flat
        # spectral_profile = lambda w: 1.

        Ebb = np.array([spectral_profile(omega * (1. + (mode + mode_offsets[int(mode+m_broadband)]) * omega_m / omega)) for mode in modes_broadband])
        # Normalization : sum of all spectral intensity line = 1
        Ebb = Ebb / np.sqrt(np.sum(Ebb**2))


    def ERPP(y,z,imode,imode_tY,imode_tZ,imode_l,phik) :
        '''
        Formula (24) of "Cross-beam energy transfer between spatially smoothed laser beams" [A. Oudin, A. Debayle, C. Ruyer]
        Spatial envelope definition at x=0 of the simulation domain.
        For a fixed SSD mode. SSD is treated as a Laser() superposition at different frequency.
        '''

        X,Y,Z = transform_3d(0,y,z,x_focus,y_focus,z_focus,Lf,incidence_angle)

        Lfw = Lf*(1+alpha_x*imode_l*omega_m_longi)
        # K   = sqrt( fabs( k0/(2*X) - 1/R**2 ) )
        K = sqrt( fabs( k0*(Lfw-X)/(2*X*Lfw) ) )
        sum_erfm = 0+0*1j
        sum_erfm_y = 0+0*1j
        sum_erfm_z = 0+0*1j
        factm    = 0+0*1j

        if (temporal_smoothing == None) & ((imode_tY != 0) | (imode_tZ != 0)  | (imode_l != 0)):
            raise Exception("Input inconsistency : No temporal smoothing selected but non-zero 'modulation depth'")

        # Valid for X<L
        if X<Lfw :
            factm = (1/np.sqrt(pi))*0.5*sqrt(Lfw/(Lfw-X))*exp(-1j*k0*Y**2/(2*(Lfw-X)) + 1j*(imode_tY*alpha_t*Y-(imode_tY*alpha_t)**2*X/(2*k0))*Lfw/(Lfw-X)) # Phase RPP+TSSD
            factm *= (1/np.sqrt(pi))*0.5*sqrt(Lfw/(Lfw-X))*exp(-1j*k0*Z**2/(2*(Lfw-X)) + 1j*(imode_tZ*alpha_t*Z-(imode_tZ*alpha_t)**2*X/(2*k0))*Lfw/(Lfw-X))
            for ny in range (0,Ny):
                for nz in range (0,Nz):
                    sum_erfm_y = (erf(exp(-1j*pi/4)*K*(krpp_y[ny+1]-(Y-imode_tY*alpha_t*X/k0)*Lfw/(Lfw-X))) - erf(exp(-1j*pi/4)*K*(krpp_y[ny]-(Y-imode_tY*alpha_t*X/k0)*Lfw/(Lfw-X))))
                    sum_erfm_z = (erf(exp(-1j*pi/4)*K*(krpp_z[nz+1]-(Z-imode_tZ*alpha_t*X/k0)*Lfw/(Lfw-X))) - erf(exp(-1j*pi/4)*K*(krpp_z[nz]-(Z-imode_tZ*alpha_t*X/k0)*Lfw/(Lfw-X))))
                    sum_erfm += sum_erfm_y*sum_erfm_z*exp(1j*phik[ny*Nz+nz])
        # At focus
        elif X==Lfw :
           factm = exp(-1j*pi*0.25)*sqrt(k0*dy*dy/(2*pi*pi*Lfw))*exp(1j*k0*Y**2/(2*Lfw))*sin(k0*d/(2*Lfw)*(Y-imode_tY*alpha_t*X/k0))/(k0*d/(2*Lfw)*(Y-imode_tY*alpha_t*X/k0))
           factm *= exp(-1j*pi*0.25)*sqrt(k0*dz*dz/(2*pi*pi*Lfw))*exp(1j*k0*Z**2/(2*Lfw))*sin(k0*d/(2*Lfw)*(Z-imode_tZ*alpha_t*X/k0))/(k0*d/(2*Lfw)*(Z-imode_tZ*alpha_t*X/k0))
           for ny in range (0,Ny):
               for nz in range (0,Nz):
                   sum_erfm_y = exp(-1j*k0/Lfw*(Y-imode_tY*alpha_t*X/k0)*(krpp_y[ny+1]+krpp_y[ny])/2)
                   sum_erfm_z = exp(-1j*k0/Lfw*(Z-imode_tZ*alpha_t*X/k0)*(krpp_z[nz+1]+krpp_z[nz])/2)
                   sum_erfm += sum_erfm_y*sum_erfm_z*exp(1j*phik[ny*Nz+nz])
        # Beyond focus
        else :
            factm = (1/np.sqrt(pi))*0.5*sqrt(Lfw/fabs(Lfw-X))*exp(-1j*k0*Y**2/(2*(Lfw-X)) + 1j*(imode_tY*alpha_t*Y-(imode_tY*alpha_t)**2*X/(2*k0))*Lfw/(Lfw-X))*exp(-1j*pi*0.5)# Phase RPP+TSSD
            factm *= (1/np.sqrt(pi))*0.5*sqrt(Lfw/fabs(Lfw-X))*exp(-1j*k0*Z**2/(2*(Lfw-X)) + 1j*(imode_tZ*alpha_t*Z-(imode_tZ*alpha_t)**2*X/(2*k0))*Lfw/(Lfw-X))*exp(-1j*pi*0.5)
            for ny in range (0,Ny):
                for nz in range (0,Nz):
                    sum_erfm_y = (erf(exp(+1j*pi/4)*fabs(K)*(krpp_y[ny+1]-(Y-imode_tY*alpha_t*X/k0)*Lfw/(Lfw-X))) - erf(exp(+1j*pi/4)*fabs(K)*(krpp_y[ny]-(Y-imode_tY*alpha_t*X/k0)*Lfw/(Lfw-X))))
                    sum_erfm_z = (erf(exp(+1j*pi/4)*fabs(K)*(krpp_z[nz+1]-(Z-imode_tZ*alpha_t*X/k0)*Lfw/(Lfw-X))) - erf(exp(+1j*pi/4)*fabs(K)*(krpp_z[nz]-(Z-imode_tZ*alpha_t*X/k0)*Lfw/(Lfw-X))))
                    sum_erfm += sum_erfm_y*sum_erfm_z*exp(1j*phik[ny*Nz+nz])

        if temporal_smoothing==None:
            Einit = sum_erfm*factm*exp(1j*k0*X)#*exp(1j*k0*X*imode_l*omega_m_longi/k0)*exp(1j*k0*X*imode_t*omega_m_trans/k0)
        elif (temporal_smoothing=='TSSD') | (temporal_smoothing=='LSSD'):
            if direction=='y':
                Einit = jv(imode_tY,m_trans)*jv(imode_l,m_longi)*sum_erfm*factm*exp(1j*k0*X)*exp(1j*k0*X*imode_l*omega_m_longi/k0)*exp(1j*k0*X*imode_tY*omega_m_trans/k0)
            elif direction=='z':
                Einit = jv(imode_tZ,m_trans)*jv(imode_l,m_longi)*sum_erfm*factm*exp(1j*k0*X)*exp(1j*k0*X*imode_l*omega_m_longi/k0)*exp(1j*k0*X*imode_tZ*omega_m_trans/k0)
            else :
                raise Exception("'direction' parameter for TSSD unknown")
        elif temporal_smoothing=='Broadband':
            Einit = Ebb[imode]*sum_erfm*factm*exp(1j*k0*X)*exp(1j*phase_w[imode])*exp(1j*k0*X*imode*omega_m/k0)
        else :
            raise Exception("Temporal_smoothing method not implemented yet")

        Amp,Phase = polar(Einit)
        return Amp,Phase

    def ERPP_ampBz(y,z,imode_,imode_tY_,imode_tZ_,imode_l_,phik_) :
        return amplitudeZ*space_envelope(y,z)*ERPP(y,z,imode=imode_,imode_tY=imode_tY_,imode_tZ=imode_tZ_,imode_l=imode_l_,phik=phik_)[0]
    def ERPP_ampBy(y,z,imode_,imode_tY_,imode_tZ_,imode_l_,phik_) :
        return amplitudeY*space_envelope(y,z)*ERPP(y,z,imode=imode_,imode_tY=imode_tY_,imode_tZ=imode_tZ_,imode_l=imode_l_,phik=phik_)[0]
    def ERPP_phaseBz(y,z,imode_,imode_tY_,imode_tZ_,imode_l_,phik_) :
        return ERPP(y,z,imode=imode_,imode_tY=imode_tY_,imode_tZ=imode_tZ_,imode_l=imode_l_,phik=phik_)[1]-phase_zero+delay_phase[0]
    def ERPP_phaseBy(y,z,imode_,imode_tY_,imode_tZ_,imode_l_,phik_) :
        return ERPP(y,z,imode=imode_,imode_tY=imode_tY_,imode_tZ=imode_tZ_,imode_l=imode_l_,phik=phik_)[1]-phase_zero+delay_phase[1]

    # Encapsulated function to avoid warning
    def _mk_amp_By(im, itY, itZ, il, pk):
        return lambda y,z: ERPP_ampBy(y, z, imode_=im, imode_tY_=itY, imode_tZ_=itZ, imode_l_=il, phik_=pk)
    def _mk_amp_Bz(im, itY, itZ, il, pk):
        return lambda y,z: ERPP_ampBz(y, z, imode_=im, imode_tY_=itY, imode_tZ_=itZ, imode_l_=il, phik_=pk)
    def _mk_phase_By(im, itY, itZ, il, pk):
        return lambda y,z: ERPP_phaseBy(y, z, imode_=im, imode_tY_=itY, imode_tZ_=itZ, imode_l_=il, phik_=pk)
    def _mk_phase_Bz(im, itY, itZ, il, pk):
        return lambda y,z: ERPP_phaseBz(y, z, imode_=im, imode_tY_=itY, imode_tZ_=itZ, imode_l_=il, phik_=pk)

    fct_amp_By = []
    fct_amp_Bz = []
    fct_phase_By = []
    fct_phase_Bz = []

    if temporal_smoothing=='Broadband':
        phik_base = phik.copy()
        for mode in modes_broadband :
            if rpp_per_mode=='Stardriver':
                if len(rpp_seed_per_mode)!=len(modes_broadband):
                    raise Exception("len(rpp_seed_per_mode): "+str(len(rpp_seed_per_mode))+". len(modes_broadband): "+str(len(modes_broadband))+". Length of rpp_seed_per_mode have to be equal to 2 x modulation_depth + 1 ")
                phik = np.zeros(Ntot)
                np.random.seed(rpp_seed_per_mode[mode+m_broadband]) # Meme suite de nombre aleatoire utilisee pour comparer des cas avec meme lame de phase
                phikinit = np.random.rand(Ntot)
                for i in range(0,Ntot):
                    phik[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi
            elif rpp_per_mode=='ISI':
                phik_mode = phik_base.copy()
                delta_t_y = rpp_seed_per_mode[0] * 2*pi / (2 * m_broadband * omega_m)
                delta_t_z = rpp_seed_per_mode[1] * 2*pi / (2 * m_broadband * omega_m) # Separable 1D echelon. Ny plus Nz independant beamlet and not Ny x Nz
                omega_k = omega * (1. + (mode+mode_offsets[mode+m_broadband]) * omega_m / omega)
                for ny in range(0, Ny):
                    for nz in range(0, Nz):
                        phik_mode[ny*Nz+nz] += omega_k * (ny * delta_t_y + nz * delta_t_z)
                phik_mode = phik_mode % (2*pi)
                phik = phik_mode
            else :
                phik = 1*phik
            #fct_amp_By.append(lambda y,z,imode_tmp=mode,imode_tY_tmp=0,imode_tZ_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_ampBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_amp_Bz.append(lambda y,z,imode_tmp=mode,imode_tY_tmp=0,imode_tZ_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_ampBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_phase_By.append(lambda y,z,imode_tmp=mode,imode_tY_tmp=0,imode_tZ_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_phaseBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_phase_Bz.append(lambda y,z,imode_tmp=mode,imode_tY_tmp=0,imode_tZ_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_phaseBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            fct_amp_By.append(_mk_amp_By(mode, 0, 0, 0, phik))
            fct_amp_Bz.append(_mk_amp_Bz(mode, 0, 0, 0, phik))
            fct_phase_By.append(_mk_phase_By(mode, 0, 0, 0, phik))
            fct_phase_Bz.append(_mk_phase_Bz(mode, 0, 0, 0, phik))
        fct_amp_By = np.array(fct_amp_By)
        fct_amp_Bz = np.array(fct_amp_Bz)
        fct_phase_By = np.array(fct_phase_By)
        fct_phase_Bz = np.array(fct_phase_Bz)
    else :
        for mode_t in modes_trans :
            for mode_l in modes_longi :
                if (m_trans==0) | (direction=='y') :
                    #fct_amp_By.append(lambda y,z,imode_tmp=0,imode_tY_tmp=1*mode_t,imode_tZ_tmp=0*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_amp_Bz.append(lambda y,z,imode_tmp=0,imode_tY_tmp=1*mode_t,imode_tZ_tmp=0*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_phase_By.append(lambda y,z,imode_tmp=0,imode_tY_tmp=1*mode_t,imode_tZ_tmp=0*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_phase_Bz.append(lambda y,z,imode_tmp=0,imode_tY_tmp=1*mode_t,imode_tZ_tmp=0*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    fct_amp_By.append(_mk_amp_By(0, mode_t, 0, mode_l, phik))
                    fct_amp_Bz.append(_mk_amp_Bz(0, mode_t, 0, mode_l, phik))
                    fct_phase_By.append(_mk_phase_By(0, mode_t, 0, mode_l, phik))
                    fct_phase_Bz.append(_mk_phase_Bz(0, mode_t, 0, mode_l, phik))
                elif direction=='z':
                    #fct_amp_By.append(lambda y,z,imode_tmp=0,imode_tY_tmp=0*mode_t,imode_tZ_tmp=1*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_amp_Bz.append(lambda y,z,imode_tmp=0,imode_tY_tmp=0*mode_t,imode_tZ_tmp=1*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_phase_By.append(lambda y,z,imode_tmp=0,imode_tY_tmp=0*mode_t,imode_tZ_tmp=1*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_phase_Bz.append(lambda y,z,imode_tmp=0,imode_tY_tmp=0*mode_t,imode_tZ_tmp=1*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    fct_amp_By.append(_mk_amp_By(0, 0, mode_t, mode_l, phik))
                    fct_amp_Bz.append(_mk_amp_Bz(0, 0,mode_t, 0, mode_l, phik))
                    fct_phase_By.append(_mk_phase_By(0, 0, mode_t, mode_l, phik))
                    fct_phase_Bz.append(_mk_phase_Bz(0, 0, mode_t, mode_l, phik))
                else :
                     raise Exception(" m_trans != 0 and direction for transverse SSD unknown : Have to be 'y' or 'z' ")
        fct_amp_By = np.reshape(np.array(fct_amp_By),(2*m_trans+1,2*m_longi+1))
        fct_amp_Bz = np.reshape(np.array(fct_amp_Bz),(2*m_trans+1,2*m_longi+1))
        fct_phase_By = np.reshape(np.array(fct_phase_By),(2*m_trans+1,2*m_longi+1))
        fct_phase_Bz = np.reshape(np.array(fct_phase_Bz),(2*m_trans+1,2*m_longi+1))

    if temporal_smoothing=='Broadband':
        for mode in modes_broadband :
            im = int(mode+m_broadband)
            Laser(
                box_side       = box_side,
                omega          = omega*(1.+(mode+mode_offsets[im])*omega_m/omega),
                # omega          = omega,
                # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                time_envelope  = time_envelope,
                space_envelope = [fct_amp_By[im],fct_amp_Bz[im]],
                phase          = [fct_phase_By[im],fct_phase_Bz[im]],
                delay_phase    = delay_phase
            )
    else :
        if mode2generate_trans != None :
            mode_t = 1.*mode2generate_trans
            if mode2generate_longi != None :
                mode_l = 1.*mode2generate_longi
                im_t = int(mode_t+m_trans)
                im_l = int(mode_l+m_longi)
                Laser(
                    box_side       = box_side,
                    omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                    # omega          = omega,
                    # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                    time_envelope  = time_envelope,
                    space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                    phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                    delay_phase    = delay_phase
                )
            else :
                for mode_l in modes_longi :
                    im_t = int(mode_t+m_trans)
                    im_l = int(mode_l+m_longi)
                    Laser(
                        box_side       = box_side,
                        omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                        # omega          = omega,
                        # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                        time_envelope  = time_envelope,
                        space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                        phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                        delay_phase    = delay_phase
                    )
        else :
            if mode2generate_longi != None :
                mode_l = mode2generate_longi
                for mode_t in modes_trans :
                    im_t = int(mode_t+m_trans)
                    im_l = int(mode_l+m_longi)
                    Laser(
                        box_side       = box_side,
                        omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                        # omega          = omega,
                        # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega)),
                        time_envelope  = time_envelope,
                        space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                        phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                        delay_phase    = delay_phase
                    )
            else :
                for mode_t in modes_trans :
                    for mode_l in modes_longi :
                        im_t = int(mode_t+m_trans)
                        im_l = int(mode_l+m_longi)
                        Laser(
                            box_side       = box_side,
                            omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                            # omega          = omega,
                            # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega)),
                            time_envelope  = time_envelope,
                            space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                            phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                            delay_phase    = delay_phase
                        )

def LaserSmoothingPeriodic3D(box_side="xmin", a0=1., omega=1., focus=None, incidence_angle=0.,polarization_phi=0.,ellipticity=0.,phase_zero=0.,
               Lf=3.00e6,fnumber=8.00,
               N=[6,6],rpp_random_seed=42,
               temporal_smoothing=None,
               omega_m=0.,modulation_depth=0,spectral_profile=lambda w: 1.,frequency_comb=False,mode_locking=False,
               temporal_freq_random_seed=1789,temporal_phi_random_seed=1793,
               rpp_per_mode=False,rpp_seed_per_mode=[42],
               omega_m_trans=0.,modulation_depth_trans=0,mode2generate_trans=None,direction='y',chirp_profile=tconstant(),
               omega_m_longi=0.,modulation_depth_longi=0,mode2generate_longi=None,
               space_envelope=lambda y,z:1.,time_envelope=tconstant()):
    '''
    Default values are in code units
    incidence_angle in radian ONLY IN (X,Y) PLANE
    a0                     : Maximum of the envelope at focal spot for 1 speckle (i.e. N=40 and no random phase between element, or N=1). Otherwise, for N=40, a = a0/sqrt(N=40) in the simulation box.
    Lf                     : Longueur focale without SSD
    fnumber                : F-number
    N                      : List of number of phase plate element per direction (for Ntot=36, then N=[6,6])
    rpp_random_seed        : Seed in order to have a Random Phase Plate (None is = no random, all element have zero phase-shift),
    temporal_smoothing     : None/'Broadband'/'TSSD'/'LSSD'
    omega_m                : modulation frequency for Broadband Laser
    modulation_depth       : depth 'm' of modulation and frequency bandwith = 2m for Broadband Laser
    frequency_comb         : False/True mode are equally spaced (modulation time) or not (no modulation time)
    mode_locking           : False/True mode have randomly chosen phase or not
    rpp_per_mode           : False/'Stardriver'/'ISI' : Same RPP for each mode / Change the RPP for each mode / Phase delay per mode
    rpp_seed_per_mode      : Seed for RRP or [parameter] for ISI echelon
    omega_m_trans          : modulation frequency for transverse TSSD
    omega_m_longi          : modulation frequency for longitudinal LSSD
    modulation_depth_trans : depth 'm' of modulation and frequency bandwith = 2m for transverse SSD
    modulation_depth_longi : depth 'm' of modulation and frequency bandwith = 2m for longitudinal SSD
    direction              : direction of transverse TSSD : 'y' or 'z'
    '''
    import numpy as np
    from math import pi, sqrt, cos, sin, tan, fabs
    from cmath import exp,rect,polar
    from scipy.special import erf,jv
    
    global Main

    if temporal_smoothing==None:
        omega_m=0.
        modulation_depth=0
        omega_m_trans=0.
        modulation_depth_trans=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='Broadband':
        omega_m_trans=0.
        modulation_depth_trans=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='TSSD':
        omega_m=0.
        modulation_depth=0
        omega_m_longi=0.
        modulation_depth_longi=0
    elif temporal_smoothing=='LSSD':
        omega_m=0.
        modulation_depth=0
        omega_m_trans=0.
        modulation_depth_trans=0

    if len(Main)==0:
        raise Exception("LaserSmoothingPeriodic3D profile has been defined before `Main()`") 
        
    k0 = omega
    Ny,Nz = N[0],N[1]
    Ntot = int(Ny*Nz)
    waist_y = fnumber*Ny*(2.00*pi/omega)
    waist_z = fnumber*Nz*(2.00*pi/omega)
    D = Lf/fnumber #taille lame de phase : On fait l'hypothese/le choix ici que l'ouverture du faisceau est identique avant la lame de phase (D et fnumber pareil pour y et z)
    dy = D/Ny #taille element lame de phase y
    dz = D/Nz #taille element lame de phase z
    Ry = sqrt(waist_y*dy/pi)
    Rz = sqrt(waist_z*dz/pi)

    x_focus,y_focus,z_focus = focus[0],focus[1],focus[2]

    El = (a0*omega/Ntot)/np.sqrt(k0*dy**2/(2*Lf*np.pi**2))/np.sqrt(k0*dz**2/(2*Lf*np.pi**2))
    # Polarization and amplitude
    dephasing, amplitudeZ, amplitudeY = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= El * cos(incidence_angle)
    amplitudeZ *= El
    delay_phase = [0., dephasing]

    krpp_y = np.linspace(-D/2,D/2,Ny+1)
    krpp_z = np.linspace(-D/2,D/2,Nz+1)

    #phik_y = np.zeros(Ny)
    #phik_z = np.zeros(Nz)
    #if rpp_random_seed != None :
    #    np.random.seed(rpp_random_seed) # Meme suite de nombre aleatoire utilisee pour comparer des cas avec meme lame de phase
    #    phikinit = np.random.rand(int(Ny+Nz))
    #    for i in range(0,Ny):
    #        phik_y[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi
    #    for i in range(Ny,Ny+Nz):
    #        phik_z[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi

    phik = np.zeros(Ntot)
    if rpp_random_seed != None :
        np.random.seed(rpp_random_seed) # Meme suite de nombre aleatoire utilisee pour comparer des cas avec meme lame de phase
        phikinit = np.random.rand(Ntot)
        for i in range(0,Ntot):
            phik[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi

    m_broadband = modulation_depth
    m_trans = modulation_depth_trans
    m_longi = modulation_depth_longi
    alpha_t = 2*pi/D
    alpha_x = 1/omega

    modes_trans = range(-m_trans,m_trans+1,1)
    modes_longi = range(-m_longi,m_longi+1,1)
    modes_broadband = range(-m_broadband,m_broadband+1,1)
    
    if temporal_smoothing=='Broadband':
        if frequency_comb :
            mode_offsets = np.zeros(len(modes_broadband))
        else :
            np.random.seed(temporal_freq_random_seed)
            mode_offsets = np.random.uniform(-0.5,0.5,len(modes_broadband))
        if mode_locking :
            phase_w = np.zeros(len(modes_broadband)) 
        else :
            np.random.seed(temporal_phi_random_seed)
            phase_w = 2*pi*np.random.rand(len(modes_broadband))
        
        # Legacy
        # Ebb = np.ones(len(modes_broadband))/np.sqrt(len(modes_broadband))

        if not callable(spectral_profile):
            raise Exception("spectral_profile must be a callable function of omega, e.g. lambda w: 1.")

        # Example 1 for intensity spectrum : Gaussian
        # sigma = 10 * omega_m
        # spectral_profile = lambda w: np.exp(-(w - omega)**2 / (2*sigma**2))
        # Example 2 for intensity spectrum : Lorentzian
        # gamma = 5 * omega_m
        # spectral_profile = lambda w: gamma / ((w - omega)**2 + gamma**2)
        # Default : Flat
        # spectral_profile = lambda w: 1.

        Ebb = np.array([spectral_profile(omega * (1. + (mode + mode_offsets[int(mode+m_broadband)]) * omega_m / omega)) for mode in modes_broadband])
        # Normalization : sum of all spectral intensity line = 1
        Ebb = Ebb / np.sqrt(np.sum(Ebb**2))

    def ERPP(y,z,imode,imode_tY,imode_tZ,imode_l,phik) :
        '''
        Formula (24) of "Cross-beam energy transfer between spatially smoothed laser beams" [A. Oudin, A. Debayle, C. Ruyer]
        Spatial envelope definition at x=0 of the simulation domain.
        For a fixed SSD mode. SSD is treated as a Laser() superposition at different frequency.
        '''

        X,Y,Z = transform_3d(0,y,z,x_focus,y_focus,z_focus,Lf,incidence_angle)

        Lfw = Lf*(1+alpha_x*imode_l*omega_m_longi)
        # K   = sqrt( fabs( k0/(2*X) - 1/R**2 ) )
        K = sqrt( fabs( k0*(Lfw-X)/(2*X*Lfw) ) )
        sum_erfm = 0+0*1j
        sum_erfm_y = 0+0*1j
        sum_erfm_z = 0+0*1j
        factm    = 0+0*1j

        if (temporal_smoothing == None) & ((imode_tY != 0) | (imode_tZ != 0)  | (imode_l != 0)):
            raise Exception("Input inconsistency : No temporal smoothing selected but non-zero 'modulation depth'")

        factm = exp(-1j*pi*0.25)*sqrt(k0*dy*dy/(2*pi*pi*Lfw))
        factm *= exp(-1j*pi*0.25)*sqrt(k0*dz*dz/(2*pi*pi*Lfw))
        for ny in range (0,Ny):
            for nz in range (0,Nz):
                sum_erfm_y = exp(-1j*k0/Lfw*(Y-imode_tY*alpha_t*X/k0)*(krpp_y[ny+1]+krpp_y[ny])/2)
                sum_erfm_z = exp(-1j*k0/Lfw*(Z-imode_tZ*alpha_t*X/k0)*(krpp_z[nz+1]+krpp_z[nz])/2)
                sum_erfm += sum_erfm_y*sum_erfm_z*exp(1j*phik[ny*Nz+nz])

        if temporal_smoothing==None:
            Einit = sum_erfm*factm*exp(1j*k0*X)#*exp(1j*k0*X*imode_l*omega_m_longi/k0)*exp(1j*k0*X*imode_t*omega_m_trans/k0)
        elif (temporal_smoothing=='TSSD') | (temporal_smoothing=='LSSD'):
            if direction=='y':
                Einit = jv(imode_tY,m_trans)*jv(imode_l,m_longi)*sum_erfm*factm*exp(1j*k0*X)*exp(1j*k0*X*imode_l*omega_m_longi/k0)*exp(1j*k0*X*imode_tY*omega_m_trans/k0)
            elif direction=='z':
                Einit = jv(imode_tZ,m_trans)*jv(imode_l,m_longi)*sum_erfm*factm*exp(1j*k0*X)*exp(1j*k0*X*imode_l*omega_m_longi/k0)*exp(1j*k0*X*imode_tZ*omega_m_trans/k0)
            else :
                raise Exception("'direction' parameter for TSSD unknown")
        elif temporal_smoothing=='Broadband':
            Einit = Ebb[imode]*sum_erfm*factm*exp(1j*k0*X)*exp(1j*phase_w[imode])*exp(1j*k0*X*imode*omega_m/k0)
        else :
            raise Exception("Temporal_smoothing method not implemented yet")

        Amp,Phase = polar(Einit)
        return Amp,Phase

    def ERPP_ampBz(y,z,imode_,imode_tY_,imode_tZ_,imode_l_,phik_) :
        return amplitudeZ*space_envelope(y,z)*ERPP(y,z,imode=imode_,imode_tY=imode_tY_,imode_tZ=imode_tZ_,imode_l=imode_l_,phik=phik_)[0]
    def ERPP_ampBy(y,z,imode_,imode_tY_,imode_tZ_,imode_l_,phik_) :
        return amplitudeY*space_envelope(y,z)*ERPP(y,z,imode=imode_,imode_tY=imode_tY_,imode_tZ=imode_tZ_,imode_l=imode_l_,phik=phik_)[0]
    def ERPP_phaseBz(y,z,imode_,imode_tY_,imode_tZ_,imode_l_,phik_) :
        return ERPP(y,z,imode=imode_,imode_tY=imode_tY_,imode_tZ=imode_tZ_,imode_l=imode_l_,phik=phik_)[1]-phase_zero+delay_phase[0]
    def ERPP_phaseBy(y,z,imode_,imode_tY_,imode_tZ_,imode_l_,phik_) :
        return ERPP(y,z,imode=imode_,imode_tY=imode_tY_,imode_tZ=imode_tZ_,imode_l=imode_l_,phik=phik_)[1]-phase_zero+delay_phase[1]

    # Encapsulated function to avoid warning
    def _mk_amp_By(im, itY, itZ, il, pk):
        return lambda y,z: ERPP_ampBy(y, z, imode_=im, imode_tY_=itY, imode_tZ_=itZ, imode_l_=il, phik_=pk)
    def _mk_amp_Bz(im, itY, itZ, il, pk):
        return lambda y,z: ERPP_ampBz(y, z, imode_=im, imode_tY_=itY, imode_tZ_=itZ, imode_l_=il, phik_=pk)
    def _mk_phase_By(im, itY, itZ, il, pk):
        return lambda y,z: ERPP_phaseBy(y, z, imode_=im, imode_tY_=itY, imode_tZ_=itZ, imode_l_=il, phik_=pk)
    def _mk_phase_Bz(im, itY, itZ, il, pk):
        return lambda y,z: ERPP_phaseBz(y, z, imode_=im, imode_tY_=itY, imode_tZ_=itZ, imode_l_=il, phik_=pk)

    fct_amp_By = []
    fct_amp_Bz = []
    fct_phase_By = []
    fct_phase_Bz = []

    if temporal_smoothing=='Broadband':
        phik_base = phik.copy()
        for mode in modes_broadband :
            if rpp_per_mode=='Stardriver':
                if len(rpp_seed_per_mode)!=len(modes_broadband):
                    raise Exception("len(rpp_seed_per_mode): "+str(len(rpp_seed_per_mode))+". len(modes_broadband): "+str(len(modes_broadband))+". Length of rpp_seed_per_mode have to be equal to 2 x modulation_depth + 1 ")
                phik = np.zeros(Ntot)
                np.random.seed(rpp_seed_per_mode[mode+m_broadband]) # Meme suite de nombre aleatoire utilisee pour comparer des cas avec meme lame de phase
                phikinit = np.random.rand(Ntot)
                for i in range(0,Ntot):
                    phik[i] = 2*pi*phikinit[i] # remplissage avec phi entre 0 et 2pi
            elif rpp_per_mode=='ISI':
                phik_mode = phik_base.copy()
                delta_t_y = rpp_seed_per_mode[0] * 2*pi / (2 * m_broadband * omega_m)
                delta_t_z = rpp_seed_per_mode[1] * 2*pi / (2 * m_broadband * omega_m) # Separable 1D echelon. Ny plus Nz independant beamlet and not Ny x Nz
                omega_k = omega * (1. + (mode+mode_offsets[mode+m_broadband]) * omega_m / omega)
                for ny in range(0, Ny):
                    for nz in range(0, Nz):
                        phik_mode[ny*Nz+nz] += omega_k * (ny * delta_t_y + nz * delta_t_z)
                phik_mode = phik_mode % (2*pi)
                phik = phik_mode
            else :
                phik = 1*phik
            #fct_amp_By.append(lambda y,z,imode_tmp=mode,imode_tY_tmp=0,imode_tZ_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_ampBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_amp_Bz.append(lambda y,z,imode_tmp=mode,imode_tY_tmp=0,imode_tZ_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_ampBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_phase_By.append(lambda y,z,imode_tmp=mode,imode_tY_tmp=0,imode_tZ_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_phaseBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            #fct_phase_Bz.append(lambda y,z,imode_tmp=mode,imode_tY_tmp=0,imode_tZ_tmp=0,imode_l_tmp=0,phik_tmp=phik: ERPP_phaseBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
            fct_amp_By.append(_mk_amp_By(mode, 0, 0, 0, phik))
            fct_amp_Bz.append(_mk_amp_Bz(mode, 0, 0, 0, phik))
            fct_phase_By.append(_mk_phase_By(mode, 0, 0, 0, phik))
            fct_phase_Bz.append(_mk_phase_Bz(mode, 0, 0, 0, phik))
        fct_amp_By = np.array(fct_amp_By)
        fct_amp_Bz = np.array(fct_amp_Bz)
        fct_phase_By = np.array(fct_phase_By)
        fct_phase_Bz = np.array(fct_phase_Bz)
    else :
        for mode_t in modes_trans :
            for mode_l in modes_longi :
                if (m_trans==0) | (direction=='y') :
                    #fct_amp_By.append(lambda y,z,imode_tmp=0,imode_tY_tmp=1*mode_t,imode_tZ_tmp=0*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_amp_Bz.append(lambda y,z,imode_tmp=0,imode_tY_tmp=1*mode_t,imode_tZ_tmp=0*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_phase_By.append(lambda y,z,imode_tmp=0,imode_tY_tmp=1*mode_t,imode_tZ_tmp=0*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_phase_Bz.append(lambda y,z,imode_tmp=0,imode_tY_tmp=1*mode_t,imode_tZ_tmp=0*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    fct_amp_By.append(_mk_amp_By(0, mode_t, 0, mode_l, phik))
                    fct_amp_Bz.append(_mk_amp_Bz(0, mode_t, 0, mode_l, phik))
                    fct_phase_By.append(_mk_phase_By(0, mode_t, 0, mode_l, phik))
                    fct_phase_Bz.append(_mk_phase_Bz(0, mode_t, 0, mode_l, phik))
                elif direction=='z':
                    #fct_amp_By.append(lambda y,z,imode_tmp=0,imode_tY_tmp=0*mode_t,imode_tZ_tmp=1*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_amp_Bz.append(lambda y,z,imode_tmp=0,imode_tY_tmp=0*mode_t,imode_tZ_tmp=1*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_ampBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_phase_By.append(lambda y,z,imode_tmp=0,imode_tY_tmp=0*mode_t,imode_tZ_tmp=1*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBy(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    #fct_phase_Bz.append(lambda y,z,imode_tmp=0,imode_tY_tmp=0*mode_t,imode_tZ_tmp=1*mode_t,imode_l_tmp=mode_l,phik_tmp=phik: ERPP_phaseBz(y,z,imode_=imode_tmp,imode_tY_=imode_tY_tmp,imode_tZ_=imode_tZ_tmp,imode_l_=imode_l_tmp,phik_=phik_tmp))
                    fct_amp_By.append(_mk_amp_By(0, 0, mode_t, mode_l, phik))
                    fct_amp_Bz.append(_mk_amp_Bz(0, 0,mode_t, 0, mode_l, phik))
                    fct_phase_By.append(_mk_phase_By(0, 0, mode_t, mode_l, phik))
                    fct_phase_Bz.append(_mk_phase_Bz(0, 0, mode_t, mode_l, phik))
                else :
                     raise Exception(" m_trans != 0 and direction for transverse SSD unknown : Have to be 'y' or 'z' ")
        fct_amp_By = np.reshape(np.array(fct_amp_By),(2*m_trans+1,2*m_longi+1))
        fct_amp_Bz = np.reshape(np.array(fct_amp_Bz),(2*m_trans+1,2*m_longi+1))
        fct_phase_By = np.reshape(np.array(fct_phase_By),(2*m_trans+1,2*m_longi+1))
        fct_phase_Bz = np.reshape(np.array(fct_phase_Bz),(2*m_trans+1,2*m_longi+1))

    if temporal_smoothing=='Broadband':
        for mode in modes_broadband :
            im = int(mode+m_broadband)
            Laser(
                box_side       = box_side,
                omega          = omega*(1.+(mode+mode_offsets[im])*omega_m/omega),
                # omega          = omega,
                # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                time_envelope  = time_envelope,
                space_envelope = [fct_amp_By[im],fct_amp_Bz[im]],
                phase          = [fct_phase_By[im],fct_phase_Bz[im]],
                delay_phase    = delay_phase
            )
    else :
        if mode2generate_trans != None :
            mode_t = 1.*mode2generate_trans
            if mode2generate_longi != None :
                mode_l = 1.*mode2generate_longi
                im_t = int(mode_t+m_trans)
                im_l = int(mode_l+m_longi)
                Laser(
                    box_side       = box_side,
                    omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                    # omega          = omega,
                    # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                    time_envelope  = time_envelope,
                    space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                    phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                    delay_phase    = delay_phase
                )
            else :
                for mode_l in modes_longi :
                    im_t = int(mode_t+m_trans)
                    im_l = int(mode_l+m_longi)
                    Laser(
                        box_side       = box_side,
                        omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                        # omega          = omega,
                        # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega))
                        time_envelope  = time_envelope,
                        space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                        phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                        delay_phase    = delay_phase
                    )
        else :
            if mode2generate_longi != None :
                mode_l = mode2generate_longi
                for mode_t in modes_trans :
                    im_t = int(mode_t+m_trans)
                    im_l = int(mode_l+m_longi)
                    Laser(
                        box_side       = box_side,
                        omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                        # omega          = omega,
                        # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega)),
                        time_envelope  = time_envelope,
                        space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                        phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                        delay_phase    = delay_phase
                    )
            else :
                for mode_t in modes_trans :
                    for mode_l in modes_longi :
                        im_t = int(mode_t+m_trans)
                        im_l = int(mode_l+m_longi)
                        Laser(
                            box_side       = box_side,
                            omega          = omega*(1.+mode_t*omega_m_trans/omega+mode_l*omega_m_longi/omega),
                            # omega          = omega,
                            # chirp_profile  = tpolynomial(t0=0.0, order0=(1.+mode*omega_m/omega)),
                            time_envelope  = time_envelope,
                            space_envelope = [fct_amp_By[im_t,im_l],fct_amp_Bz[im_t,im_l]],
                            phase          = [fct_phase_By[im_t,im_l],fct_phase_Bz[im_t,im_l]],
                            delay_phase    = delay_phase
                        )

def LaserEnvelopeGaussian3D( a0=1., omega=1., focus=None, waist=3., time_envelope=tconstant(),
        envelope_solver = "explicit",Envelope_boundary_conditions = [["reflective"]], box_side = "inside",
        polarization_phi = 0.,ellipticity = 0.):
    import numpy as np
    assert len(focus)==3, "LaserEnvelopeGaussian3D: focus must be a list of length 3."
    assert box_side in ("xmin", "inside"), "LaserEnvelopeGaussian3D: box_side must be either 'inside' or 'xmin'."
    
    def gaussian_beam3D(x,y,z):
        polarization_amplitude_factor = 1/np.sqrt(1.+ellipticity**2)
        Zr = omega * waist**2/2.
        w  = np.sqrt(1./(1.+   ( (x-focus[0])/Zr  )**2 ) )
        coeff = omega * (x-focus[0]) * w**2 / (2.*Zr**2)
        phase = coeff * ( (y-focus[1])**2 + (z-focus[2])**2 )
        exponential_with_total_phase = np.exp(1j*(phase-np.arctan( (x-focus[0])/Zr )))
        invWaist2 = (w/waist)**2
        spatial_amplitude = a0*polarization_amplitude_factor* w * np.exp( -invWaist2*(  (y-focus[1])**2 + (z-focus[2])**2 )  )
        return spatial_amplitude * exponential_with_total_phase
    
    if (box_side=="inside"):
        def envelope_profile(x,y,z,t):
            return gaussian_beam3D(x,y,z)*(np.vectorize(time_envelope)(t))
    else: # box_side=="xmin"
        def envelope_profile(y,z,t):
            return gaussian_beam3D(0,y,z)*(time_envelope(t))

    # Create Laser Envelope
    LaserEnvelope(
        omega                        = omega,
        envelope_profile             = envelope_profile,
        envelope_solver              = envelope_solver,
        box_side                     = box_side,
        Envelope_boundary_conditions = Envelope_boundary_conditions,
        polarization_phi             = polarization_phi,
        ellipticity                  = ellipticity
    )

def LaserEnvelopeCircularFlattenedGaussian3D( a0=1., omega=1., focus=None, waist=3., time_envelope=tconstant(),
        envelope_solver = "explicit",Envelope_boundary_conditions = [["reflective"]], box_side = "inside",
        polarization_phi = 0.,ellipticity = 0.,order_N=10,flattened_intensity_position="far_from_focus"):
    import numpy as np
    import scipy.special as sp
    assert len(focus)==3, "LaserEnvelopeCircularFlattenedGaussian3D: focus must be a list of length 3."
    assert box_side in ("xmin", "inside"), "LaserEnvelopeCircularFlattenedGaussian3D: box_side must be either 'inside' or 'xmin'."
    assert isinstance(order_N, int), "LaserEnvelopeCircularFlattenedGaussian3D: order_N must be an integer."
    assert flattened_intensity_position in ("far_from_focus", "at_focus"), (
    "LaserEnvelopeCircularFlattenedGaussian3D: flattened_intensity_position must be either 'at_focus' or 'far_from_focus'.")

    # Effective waist, normalized
    waist_corrected = (
                       waist * np.sqrt(order_N + 1) if flattened_intensity_position == "far_from_focus"
                       else waist / np.sqrt(order_N + 1)
                       )

    # Effective Rayleigh length, normalized
    x_R  = omega * waist_corrected**2/2.

    # Store the Laguerre-Gauss (LG) mode coefficients
    cn = np.zeros(order_N+1)
    for n in range(order_N+1):
        m_values = np.arange(n, order_N+1)
        cn[n]    = np.sum((1./2)**m_values * sp.binom(m_values,n))

    # The LG mode coefficients have alternating signs
    # if the flattened profile is at focus
    if flattened_intensity_position == "at_focus":
        cn = cn*(-1.)**np.arange(order_N+1)

    # Normalization constant to have a0 as peak field
    normalization_constant = 1. if (flattened_intensity_position=="at_focus") else (order_N+1)

    # Store Laguerre polynomials
    def store_Laguerre_polynomials(x, order_N):
        # Returns an array of Laguerre polynomials using recursion relations
        L = np.empty((order_N+1,) + np.shape(x), dtype=float)
        for n in range(0, order_N+1):
            if n==0:
                L[n] = 1.
            elif n==1:
                L[n] = 1.-x
            else:
                L[n] = (((2*n - 1) - x) * L[n-1] - (n - 1) * L[n-2]) / n
        return L

    polarization_amplitude_factor = 1/np.sqrt(1.+ellipticity**2)

    # Circular flattened Gauss definition in 3D Cartesian geometry
    def circularFlattenedGaussianBeam3D(x,y,z):
        # x, y and z can be numbers or arrays: they are treated as arrays (at least 1 element)
        # so that the mask below always works, and the result is given back with the shape of the inputs
        input_shape    = np.broadcast(x, y, z).shape
        x, y, z        = np.broadcast_arrays(np.atleast_1d(np.asarray(x, dtype=float)),
                                             np.atleast_1d(np.asarray(y, dtype=float)),
                                             np.atleast_1d(np.asarray(z, dtype=float)))
        # LG mode waist at x
        w              = waist_corrected * np.sqrt(1 + ((x-focus[0]) /x_R)**2)
        # LG mode Gouy phase argument at x, to multiply by the the mode factor
        Gouy_phase_arg = np.arctan2((x-focus[0]),x_R)
        # LG mode curved wavefront at x
        one_ov_R       = (x - focus[0]) / ((x - focus[0])**2 + x_R**2)
        # The model is circularly symmetric, so it only depends on r
        r              = np.sqrt((y-focus[1])**2 + (z-focus[2])**2)
        curved_phase_r = np.exp(1j * omega * r**2 * one_ov_R / 2 )
        # LG mode exponential decay
        exp_along_r    = np.exp(-r**2 / w**2)
        # Precompute the Laguerre polynomials
        mask           = exp_along_r > 0.
        r_sq_scaled    = 2 * r**2 / w**2
        L = np.zeros((order_N+1,) + r.shape, dtype=float)
        if np.any(mask):
            # Only evaluate Laguerre polynomials where the Gaussian has not underflown to zero
            L[:,mask]  = store_Laguerre_polynomials(r_sq_scaled[mask], order_N)
            # Convert the nan to zero, that can happen only when the exponential is ~0
            L          = np.nan_to_num(L,nan=0.0,posinf=0.0,neginf=0.0) 
        # Sum the LG modes parts that change for each mode
        LG_field_along_r = np.zeros_like(r,dtype=complex)
        for n in range(0, order_N+1):
            LG_field_along_r += cn[n] * L[n] * np.exp(-1j*(2*n+1.)*Gouy_phase_arg)
        # Multiply by the part in common for all modes
        LG_field_along_r = LG_field_along_r * exp_along_r * curved_phase_r * (waist_corrected/w)

        return (a0*polarization_amplitude_factor*LG_field_along_r/normalization_constant).reshape(input_shape)[()]

    if (box_side=="inside"):
        def envelope_profile(x,y,z,t):
            return circularFlattenedGaussianBeam3D(x,y,z)*(np.vectorize(time_envelope)(t))
    else: # box_side=="xmin"
        # At xmin, the transverse part is multiplied by the time profile.
        # To avoid recalculating the transverse part at each timestep,
        # a dictionary is created to store previously computed values of the transverse profile.
        # If a new (y,z) pair of coordinates is encountered, it is added to the dictionary with the
        # corresponding value of the transverse profile.
        # This makes the laser injection quicker, especially for high order_N.
        spatial_envelope_at_xmin = {}
        def envelope_profile(y,z,t):
            if np.ndim(y) > 0 or np.ndim(z) > 0:
                # call with arrays: no caching
                return circularFlattenedGaussianBeam3D(0.,y,z)*(time_envelope(t))
            if (y,z) not in spatial_envelope_at_xmin:
                # first time this (y,z) pair is met: compute it and store it
                spatial_envelope_at_xmin[(y,z)] = circularFlattenedGaussianBeam3D(0.,y,z)
            return spatial_envelope_at_xmin[(y,z)]*(time_envelope(t))

    # Create Laser Envelope
    LaserEnvelope(
        omega                        = omega,
        envelope_profile             = envelope_profile,
        envelope_solver              = envelope_solver,
        box_side                     = box_side,
        Envelope_boundary_conditions = Envelope_boundary_conditions,
        polarization_phi             = polarization_phi,
        ellipticity                  = ellipticity
    )

def LaserEnvelopeRectangularFlattenedGaussian3D( a0=1., omega=1., focus=None, waist=3., order_N=10, rectangle_rotation_angle=0.,
        time_envelope=tconstant(), envelope_solver = "explicit",Envelope_boundary_conditions = [["reflective"]], box_side = "inside",
        polarization_phi = 0.,ellipticity = 0.,flattened_intensity_position="far_from_focus"):
    import numpy as np
    import scipy.special as sp

    # waist and order_N can be given as a number (square beam) or as a list of two values
    # [first side, second side] (rectangular beam)
    # If rectangle_rotation_angle=0, the first side corresponds to the y axis
    waist_of_side   = list(waist)   if isinstance(waist,   (list, tuple)) else [waist,   waist  ]
    order_N_of_side = list(order_N) if isinstance(order_N, (list, tuple)) else [order_N, order_N]

    assert len(focus)==3, "LaserEnvelopeRectangularFlattenedGaussian3D: focus must be a list of length 3."
    assert box_side in ("xmin", "inside"), "LaserEnvelopeRectangularFlattenedGaussian3D: box_side must be either 'inside' or 'xmin'."
    assert len(waist_of_side)==2, "LaserEnvelopeRectangularFlattenedGaussian3D: waist must be a number or a list of length 2."
    assert len(order_N_of_side)==2, "LaserEnvelopeRectangularFlattenedGaussian3D: order_N must be an integer or a list of 2 integers."
    assert all(isinstance(order_N_side, int) for order_N_side in order_N_of_side), (
    "LaserEnvelopeRectangularFlattenedGaussian3D: order_N must be an integer or a list of 2 integers.")
    assert flattened_intensity_position in ("far_from_focus", "at_focus"), (
    "LaserEnvelopeRectangularFlattenedGaussian3D: flattened_intensity_position must be either 'at_focus' or 'far_from_focus'.")

    # Polarization amplitude factor
    polarization_amplitude_factor = 1/np.sqrt(1.+ellipticity**2)

    # Orientation of the rectangle in the transverse plane (y,z):
    # rectangle_rotation_angle is the angle between the first side of the rectangle and the y axis,
    # measured towards z, as polarization_phi. The angle between the polarization and the first side
    # of the rectangle is polarization_phi - rectangle_rotation_angle.
    cos_rotation = np.cos(rectangle_rotation_angle)
    sin_rotation = np.sin(rectangle_rotation_angle)

    # Normalizing quantity to have a normalized peak before the multiplication by a0
    # This recursive way of computing it avoids the overflow given by a brute force calculation
    # of the factorial
    def S_N(order_N):
        S = 0.0
        k = 1.0  # k_0 = 1
        for m in range(0, order_N+1):
            S += k
            # update a -> a_{m+1}
            k *= (2*m + 1) / (2*(m + 1))
        return S

    # Parameters of the flattened Gaussian profile along one side of the rectangle
    def parameters_of_side(waist, order_N):
        # Effective waist
        waist_corrected = (
                           waist * np.sqrt(order_N + 1) if flattened_intensity_position == "far_from_focus"
                           else waist / np.sqrt(order_N + 1)
                           )
        # Effective Rayleigh length, normalized
        x_R             = omega * waist_corrected**2/2.
        # Store the Hermite-Gauss (HG) mode coefficients
        cn = np.zeros(order_N+1)
        for n in range(order_N+1):
            m_values = np.arange(n, order_N+1)
            # computing this in log scale and then using the exponential
            # avoids overflow for high order_N
            # remember that gamma(n+1)=n!
            log_terms = (
                        -3*m_values*np.log(2.)
                        + sp.gammaln(2*m_values+1)
                        - sp.gammaln(m_values+1)
                        - sp.gammaln(m_values-n+1))
            cn[n] = np.sum(np.exp(log_terms - np.max(log_terms))) \
                        * np.exp(np.max(log_terms) - sp.gammaln(2*n+1))
        # The HG mode coefficients have alternating signs
        # if the flattened profile is far from focus
        if flattened_intensity_position == "far_from_focus":
            cn = cn*(-1.)**np.arange(order_N+1)
        normalization_constant = 1. if (flattened_intensity_position=="at_focus") else S_N(order_N)
        return order_N, waist_corrected, x_R, cn, normalization_constant

    first_side  = parameters_of_side(waist_of_side[0], order_N_of_side[0])
    second_side = parameters_of_side(waist_of_side[1], order_N_of_side[1])

    # Recursive definition of the HG modes with even index
    def even_hermite_polynomials(x, order_N):
        # Returns an array of Hermite polynomials with even index using recursion relations
        H_even = np.empty((order_N+1,) + np.shape(x), dtype=float)
        H0 = np.ones_like(x)
        H_even[0] = H0
        if order_N == 0:
            return H_even
        H1   = 2*x
        Hnm2 = H0
        Hnm1 = H1
        even = 1

        for k in range(1, 2*order_N):
            Hn = 2*x*Hnm1 - 2*k*Hnm2
            Hnm2 = Hnm1
            Hnm1 = Hn
            if (k+1) % 2 == 0:
                H_even[even] = Hn
                even += 1

        return H_even

    # Flattened Gaussian profile along one side of the rectangle (a sum of HG modes with even index).
    # Each side contributes half of the Gouy phase of the mode and a factor sqrt(waist_corrected/w),
    # so that their product is the field of a 3D beam.
    def flattened_Gaussian_along_side(x, transverse_coordinate, parameters):
        order_N, waist_corrected, x_R, cn, normalization_constant = parameters
        # HG mode waist at x
        w                = waist_corrected * np.sqrt(1 + ((x-focus[0]) /x_R)**2)
        # HG mode Gouy phase argument at x, to multiply by the the mode factor
        Gouy_phase_arg   = np.arctan2((x-focus[0]),x_R)
        # HG mode curved wavefront at x
        one_ov_R         = (x - focus[0]) / ((x - focus[0])**2 + x_R**2)
        curved_phase     = np.exp(1j * omega * transverse_coordinate**2 * one_ov_R / 2 )
        # HG mode exponential decay
        exp_transverse   = np.exp(-transverse_coordinate**2 / w**2)
        # Precompute the Hermite polynomials
        mask             = exp_transverse > 0.
        scaled_transverse_coordinate = np.sqrt(2) * transverse_coordinate / w
        H = np.zeros((order_N+1,) + transverse_coordinate.shape, dtype=float)
        if np.any(mask):
            # Only evaluate Hermite polynomials where the Gaussian has not underflown to zero
            H[:, mask]   = even_hermite_polynomials(scaled_transverse_coordinate[mask], order_N)
            # Convert the nan to zero, that can happen only when the exponential is ~0
            H            = np.nan_to_num(H,nan=0.0,posinf=0.0,neginf=0.0)
        # Sum the HG modes parts that change for each mode
        HG_field_along_side = np.zeros(transverse_coordinate.shape, dtype=complex)
        for n in range(0, order_N+1):
            HG_field_along_side += cn[n] * H[n] * np.exp(-1j*(2*n+1/2.)*Gouy_phase_arg)
        # Multiply by the part in common for all modes
        HG_field_along_side = HG_field_along_side * exp_transverse * curved_phase * np.sqrt(waist_corrected/w)

        return HG_field_along_side/normalization_constant

    # Rectangular flattened Gauss definition in 3D Cartesian geometry
    def rectangularFlattenedGaussianBeam3D(x,y,z):
        # x, y and z can be numbers or arrays: they are treated as arrays (at least 1 element)
        # so that the mask always works, and the result is given back with the shape of the inputs
        input_shape    = np.broadcast(x, y, z).shape
        x, y, z        = np.broadcast_arrays(np.atleast_1d(np.asarray(x, dtype=float)),
                                             np.atleast_1d(np.asarray(y, dtype=float)),
                                             np.atleast_1d(np.asarray(z, dtype=float)))
        # Coordinates along the two sides of the rectangle, from the propagation axis
        coordinate_along_first_side  =  cos_rotation*(y-focus[1]) + sin_rotation*(z-focus[2])
        coordinate_along_second_side = -sin_rotation*(y-focus[1]) + cos_rotation*(z-focus[2])
        # The field is the product of the flattened Gaussian profiles along the two sides
        field = ( flattened_Gaussian_along_side(x, coordinate_along_first_side,  first_side )
                * flattened_Gaussian_along_side(x, coordinate_along_second_side, second_side) )

        return (a0*polarization_amplitude_factor*field).reshape(input_shape)[()]

    if (box_side=="inside"):
        # in 3D, the "inside" profiles are evaluated on numpy arrays (also t): vectorize lets time_envelope accept them
        def envelope_profile(x,y,z,t):
            return rectangularFlattenedGaussianBeam3D(x,y,z)*(np.vectorize(time_envelope)(t))
    else: # box_side=="xmin"
        # At xmin, the transverse part is multiplied by the time profile.
        # To avoid recalculating the transverse part at each timestep,
        # a dictionary is created to store previously computed values of the transverse profile.
        # If a new (y,z) pair of coordinates is encountered, it is added to the dictionary with the
        # corresponding value of the transverse profile.
        # This makes the laser injection quicker, especially for high order_N.
        spatial_envelope_at_xmin = {}
        def envelope_profile(y,z,t):
            if np.ndim(y) > 0 or np.ndim(z) > 0:
                # call with arrays: no caching
                return rectangularFlattenedGaussianBeam3D(0.,y,z)*(time_envelope(t))
            if (y,z) not in spatial_envelope_at_xmin:
                # first time this (y,z) pair is met: compute it and store it
                spatial_envelope_at_xmin[(y,z)] = rectangularFlattenedGaussianBeam3D(0.,y,z)
            return spatial_envelope_at_xmin[(y,z)]*(time_envelope(t))

    # Create Laser Envelope
    LaserEnvelope(
        omega                        = omega,
        envelope_profile             = envelope_profile,
        envelope_solver              = envelope_solver,
        box_side                     = box_side,
        Envelope_boundary_conditions = Envelope_boundary_conditions,
        polarization_phi             = polarization_phi,
        ellipticity                  = ellipticity
    )

def LaserGaussianAM( box_side="xmin", a0=1., omega=1., focus=None, waist=3.,
        polarization_phi=0., ellipticity=0., time_envelope=tconstant(), phase_offset=0.):
    from math import cos, sin, tan, atan, sqrt, exp
    if (len(focus)<1) or (len(focus)>2): 
        print("ERROR: focus should be a list of length 1")
        exit(1)
    elif (len(focus)==2):
        print("WARNING: deprecated focus in LaserGaussianAM should be a list of length 1")
    # Polarization and amplitude
    [dephasing, amplitudeY, amplitudeZ] = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= a0 * omega
    amplitudeZ *= a0 * omega
    # Space and phase envelopes
    Zr = omega * waist**2/2.
    w  = sqrt(1./(1.+(focus[0]/Zr)**2))
    invWaist2 = (w/waist)**2
    coeff = -omega * focus[0] * w**2 / (2.*Zr**2)
    def spatial(r):
        return w * exp( -invWaist2*(r)**2 )
    def phase(r):
        return coeff * (r)**2
    # Create Laser
    Laser(
        box_side        = box_side,
        omega          = omega,
        chirp_profile  = tconstant(),
        time_envelope  = time_envelope,
        space_envelope = [ lambda r:amplitudeZ*spatial(r), lambda r:amplitudeY*spatial(r) ],
        phase          = [ lambda r:phase(r)-phase_offset+dephasing, lambda r:phase(r)-phase_offset ],
        delay_phase    = [ 0., dephasing ]
    )

def LaserCircularFlattenedGaussianAM( box_side="xmin", a0=1., omega=1., focus=None, waist=3.,
        polarization_phi=0., ellipticity=0., time_envelope=tconstant(), phase_offset=0.,
        order_N=10,flattened_intensity_position="far_from_focus"):
    import numpy as np
    import scipy.special as sp
    import cmath
    assert focus is not None and len(focus)==1, "LaserCircularFlattenedGaussianAM: focus must be a list of length 1."
    assert box_side == "xmin", "LaserCircularFlattenedGaussianAM: currently only box_side=`xmin` is supported."
    assert isinstance(order_N, int), "LaserCircularFlattenedGaussianAM: order_N must be an integer."
    assert flattened_intensity_position in ("far_from_focus", "at_focus"), (
    "LaserCircularFlattenedGaussianAM: flattened_intensity_position must be either 'at_focus' or 'far_from_focus'.")

    # Polarization and amplitude
    [dephasing, amplitudeY, amplitudeZ] = transformPolarization(polarization_phi, ellipticity)
    amplitudeY *= a0 * omega
    amplitudeZ *= a0 * omega
    delay_phase = [ 0., dephasing ]

    # Effective waist, normalized
    waist_corrected = (
                       waist * np.sqrt(order_N + 1) if flattened_intensity_position == "far_from_focus"
                       else waist / np.sqrt(order_N + 1)
                       )
    # Effective Rayleigh length, normalized
    x_R  = omega * waist_corrected**2/2.

    # Store the Laguerre-Gauss (LG) mode coefficients
    cn = np.zeros(order_N+1)
    for n in range(order_N+1):
        m_values = np.arange(n, order_N+1)
        cn[n]    = np.sum((1./2)**m_values * sp.binom(m_values,n))

    # The LG mode coefficients have alternating signs
    # if the flattened profile is at focus
    if flattened_intensity_position == "at_focus":
        cn = cn*(-1.)**np.arange(order_N+1)

    # Normalization constant to have a0 as peak field
    normalization_constant = 1. if (flattened_intensity_position=="at_focus") else (order_N+1)

    # Store Laguerre polynomials
    def store_Laguerre_polynomials(x, order_N):
        # Returns an array of Laguerre polynomials using recursion relations
        L = np.empty((order_N+1,) + np.shape(x), dtype=float)
        for n in range(0, order_N+1):
            if n==0:
                L[n] = 1.
            elif n==1:
                L[n] = 1.-x
            else:
                L[n] = (((2*n - 1) - x) * L[n-1] - (n - 1) * L[n-2]) / n
        return L

    # Compute constant terms at x=0
    x                = 0.
    # LG mode waist at x
    w                = waist_corrected * np.sqrt(1 + ((x-focus[0]) /x_R)**2)
    # LG mode Gouy phase argument at x, to multiply by the the mode factor
    Gouy_phase_arg   = np.arctan2((x-focus[0]),x_R)
    # LG mode curved wavefront at x
    one_ov_R         = (x - focus[0]) / ((x - focus[0])**2 + x_R**2)

    # Circular flattened Gaussian definition in AM Cartesian geometry
    def circular_flattened_Gaussian_beamAM(r):
        r                = np.asarray(np.abs(r))
        curved_phase_r   = np.exp(1j * omega * r**2 * one_ov_R / 2 )
        # LG mode exponential decay
        exp_along_r      = np.exp(-r**2 / w**2)
        # Precompute the Laguerre polynomials
        mask             = exp_along_r > 0.
        r_sq_scaled      = 2 * r**2 / w**2
        L = np.zeros((order_N+1,) + r.shape, dtype=float)
        if np.any(mask):
            # Only evaluate Laguerre polynomials where the Gaussian has not underflown to zero
            L[:, mask]   = store_Laguerre_polynomials(r_sq_scaled[mask], order_N)
            # convert the nan to zero, that can happen only when the exponential is ~0
            L            = np.nan_to_num(L,nan=0.0,posinf=0.0,neginf=0.0)
        # Sum the LG modes parts that change for each mode
        LG_field_along_r = np.zeros_like(r,dtype=complex)
        for n in range(0, order_N+1):
            LG_field_along_r += cn[n] * L[n] * np.exp(-1j*(2*n+1.)*Gouy_phase_arg)
        # Multiply by the part in common for all modes
        LG_field_along_r = LG_field_along_r * exp_along_r * curved_phase_r * (waist_corrected/w)

        return LG_field_along_r/normalization_constant

    # The laser is injected from xmin, so the radial profile is needed only at x=0,
    # on the radial points where Br (primal grid along r) and Bt (dual grid along r) are computed.
    # These points are all on the grid with step dr/2: r = index_r*dr/2,
    # from r = -2.5*dr to r = (nr+2.5)*dr, since along r there are always 2 ghost cells.
    # The radial profile is computed once here, so that during the simulation
    # the profile only reads a list. This avoids numpy issues with multiple OpenMP threads.
    dr                     = Main.cell_length[1]
    nr                     = Main.number_of_cells[1]
    half_dr                = 0.5*dr
    min_index_r            = -5
    max_index_r            = 2*nr + 5
    r_on_half_step_grid    = half_dr * np.arange(min_index_r, max_index_r+1)
    radial_profile_at_xmin = circular_flattened_Gaussian_beamAM(r_on_half_step_grid).tolist()
    max_list_index         = len(radial_profile_at_xmin) - 1

    def radial_profile_at_xmin_at(r):
        list_index = int(round(r/half_dr)) - min_index_r
        # Safety clip, the radial points requested should always be inside the list
        list_index = min(max(list_index, 0), max_list_index)
        return radial_profile_at_xmin[list_index]

    # Phase factors, as Python complex numbers
    exp_i_delay_phase_0      = cmath.exp(1j*delay_phase[0])
    exp_i_delay_phase_1      = cmath.exp(1j*delay_phase[1])
    exp_minus_i_phase_offset = cmath.exp(-1j*phase_offset)

    # Define the Laser block through space_time_profile_AM of Br and Bt
    def By_and_Bz_profiles(r,t):
        complex_envelope = radial_profile_at_xmin_at(r) * time_envelope(t) * exp_minus_i_phase_offset * cmath.exp(-1j*omega*t)
        By_profile       = amplitudeZ * (complex_envelope*exp_i_delay_phase_1).real
        Bz_profile       = amplitudeY * (complex_envelope*exp_i_delay_phase_0).real
        return By_profile, Bz_profile

    def Br_mode1(r,t):
        By_profile, Bz_profile = By_and_Bz_profiles(r,t)
        return By_profile       + Bz_profile*(1j)
    def Bt_mode1(r,t):
        By_profile, Bz_profile = By_and_Bz_profiles(r,t)
        return By_profile*(-1j) + Bz_profile

    space_time_profile_AM = []
    for m in range(Main.number_of_AM):
        if m == 1: # The laser envelope has azimuthal symmetry, so only mode m=1 of the field is non zero
            Br_mode_m = Br_mode1
            Bt_mode_m = Bt_mode1
        else:      # The other modes are zero everywhere
            Br_mode_m = lambda r,t: 0j
            Bt_mode_m = lambda r,t: 0j
        space_time_profile_AM.append(Br_mode_m)
        space_time_profile_AM.append(Bt_mode_m)

    Laser(
        box_side = box_side,
        space_time_profile_AM = space_time_profile_AM
    )


def LaserEnvelopeGaussianAM( a0=1., omega=1., focus=None, waist=3., time_envelope=tconstant(),
        envelope_solver = "explicit",box_side = "inside",Envelope_boundary_conditions = [["reflective"]],
        Env_pml_sigma_parameters = [[0.90,2],[10.0,2],[10.0,2]],
        Env_pml_kappa_parameters = [[1.00,1.00,2],[1.00,1.00,2],[1.00,1.00,2]],
        Env_pml_alpha_parameters = [[0.90,0.90,1],[0.75,0.75,1],[0.75,0.75,1]],
        polarization_phi = 0.,ellipticity = 0.):
    import numpy as np
    if (len(focus)<1) or (len(focus)>2): 
        print("ERROR: focus should be a list of length 1")
        exit(1)
    elif (len(focus)==2):
        print("WARNING: deprecated focus in LaserEnvelopeGaussianAM should be a list of length 1")
    assert box_side in ("xmin", "inside"), "LaserEnvelopeGaussianAM: box_side must be either 'inside' or 'xmin'."

    def gaussian_beamAM(x,r):
        polarization_amplitude_factor = 1/np.sqrt(1.+ellipticity**2)
        Zr = omega * waist**2/2.
        w  = np.sqrt(1./(1.+   ( (x-focus[0])/Zr  )**2 ) )
        coeff = omega * (x-focus[0]) * w**2 / (2.*Zr**2)
        phase = coeff * ( r**2 )
        exponential_with_total_phase = np.exp(1j*(phase-np.arctan( (x-focus[0])/Zr )))
        invWaist2 = (w/waist)**2
        spatial_amplitude = a0 * polarization_amplitude_factor * w * np.exp( -invWaist2*(  r**2  ) )
        return spatial_amplitude  * exponential_with_total_phase
        
    if (box_side=="inside"):
        def envelope_profile(x,r,t):
            return gaussian_beamAM(x,r)*(time_envelope(t))
    else: # box_side = "xmin"
        def envelope_profile(r,t):
            return gaussian_beamAM(0,r)*(time_envelope(t))
            
    # Create Laser Envelope
    LaserEnvelope(
        omega                        = omega,
        envelope_profile             = envelope_profile,
        envelope_solver              = envelope_solver,
        box_side                     = box_side,
        Envelope_boundary_conditions = Envelope_boundary_conditions,
        Env_pml_sigma_parameters     = Env_pml_sigma_parameters,
        Env_pml_kappa_parameters     = Env_pml_kappa_parameters,
        Env_pml_alpha_parameters     = Env_pml_alpha_parameters,
        polarization_phi             = polarization_phi,
        ellipticity                  = ellipticity
    )

def LaserEnvelopeCircularFlattenedGaussianAM( box_side="xmin", a0=1., omega=1., focus=None, waist=3.,
        polarization_phi=0., ellipticity=0., time_envelope=tconstant(), order_N=10,
        envelope_solver = "explicit",
        Envelope_boundary_conditions = [["reflective"]],
        Env_pml_sigma_parameters = [[0.90,2],[10.0,2],[10.0,2]],
        Env_pml_kappa_parameters = [[1.00,1.00,2],[1.00,1.00,2],[1.00,1.00,2]],
        Env_pml_alpha_parameters = [[0.90,0.90,1],[0.75,0.75,1],[0.75,0.75,1]],
        flattened_intensity_position="far_from_focus"
        ):

    import numpy as np
    import scipy.special as sp

    assert focus is not None and len(focus)==1, "LaserEnvelopeCircularFlattenedGaussianAM: focus must be a list of length 1."
    assert isinstance(order_N, int), "LaserEnvelopeCircularFlattenedGaussianAM: order_N must be an integer."
    assert box_side in ("xmin", "inside"), "LaserEnvelopeCircularFlattenedGaussianAM: box_side must be either 'inside' or 'xmin'."
    assert flattened_intensity_position in ("far_from_focus", "at_focus"), (
    "LaserEnvelopeCircularFlattenedGaussianAM: flattened_intensity_position must be either 'at_focus' or 'far_from_focus'.")

    # Polarization
    polarization_amplitude_factor = 1/np.sqrt(1.+ellipticity**2)

    # waist and Rayleigh length
    waist_corrected = (
                       waist * np.sqrt(order_N + 1) if flattened_intensity_position == "far_from_focus"
                       else waist / np.sqrt(order_N + 1)
                       )

    x_R  = omega * waist_corrected**2/2. # Rayleigh length, normalized

    # store the LG mode coefficients
    cn = np.zeros(order_N+1)
    for n in range(order_N+1):
        m_values = np.arange(n, order_N+1)
        cn[n]    = np.sum((1./2)**m_values * sp.binom(m_values,n))

    # the LG mode coefficients have alternating signs
    # if the flattened profile is at focus
    if flattened_intensity_position == "at_focus":
        cn = cn*(-1.)**np.arange(order_N+1)

    # Normalization constant to have a0 as peak field
    normalization_constant = 1. if (flattened_intensity_position=="at_focus") else (order_N+1)

    # store Laguerre polynomials
    def Laguerre_polynomials(x, order_N):
        # Returns an array of Laguerre polynomials using recursion relations
        L = np.empty((order_N+1,) + np.shape(x), dtype=float)
        for n in range(0, order_N+1):
            if n==0:
                L[n] = 1.
            elif n==1:
                L[n] = 1.-x
            else:
                L[n] = (((2*n - 1) - x) * L[n-1] - (n - 1) * L[n-2]) / n
        return L

    # circular flattened Gaussian definition in AM Cartesian geometry
    def circular_flattened_Gaussian_beamAM(x,r):

        # x and r can be numbers or arrays: they are treated as arrays (at least 1 element)
        # so that the mask below always works, and the result is given back with the shape of the inputs
        input_shape      = np.broadcast(x, r).shape
        x, r             = np.broadcast_arrays(np.atleast_1d(np.asarray(x, dtype=float)),
                                               np.atleast_1d(np.abs(np.asarray(r, dtype=float))))

        # LG mode waist at x
        w                = waist_corrected * np.sqrt(1 + ((x-focus[0]) /x_R)**2)
        # LG mode Gouy phase argument at x, to multiply by the the mode factor
        Gouy_phase_arg   = np.arctan2((x-focus[0]),x_R)
        # LG mode curved wavefront at x
        one_ov_R         = (x - focus[0]) / ((x - focus[0])**2 + x_R**2)

        curved_phase_r   = np.exp(1j * omega * r**2 * one_ov_R / 2 )
        # LG mode exponential decay
        exp_along_r      = np.exp(-r**2 / w**2)
        # precompute the Laguerre polynomials
        mask             = exp_along_r > 0.
        r_sq_scaled      = 2 * r**2 / w**2
        L                = np.zeros((order_N+1,) + r.shape, dtype=float)
        if np.any(mask):
            L[:, mask]   = Laguerre_polynomials(r_sq_scaled[mask], order_N) # Only evaluate Laguerre polynomials where the Gaussian has not underflown to zero
            L            = np.nan_to_num(L,nan=0.0,posinf=0.0,neginf=0.0)   # convert the nan to zero, that can happen only when the exponential is ~0

        # sum the LG modes parts that change for each mode
        LG_field_along_r = np.zeros(r.shape,dtype=complex)
        for n in range(0, order_N+1):
            LG_field_along_r += cn[n] * L[n] * np.exp(-1j*(2*n+1.)*Gouy_phase_arg)

        # multiply by the part in common for all modes
        LG_field_along_r = LG_field_along_r * exp_along_r * curved_phase_r * (waist_corrected/w)

        return (a0*polarization_amplitude_factor*LG_field_along_r/normalization_constant).reshape(input_shape)[()]

    # define the profile for the LaserEnvelope block
    if (box_side=="inside"):
        def envelope_profile(x,r,t):
            return circular_flattened_Gaussian_beamAM(x,r)*(np.vectorize(time_envelope)(t))
    else: # box_side=="xmin"
        # At xmin, the transverse part is multiplied by the time profile.
        # To avoid recalculating the transverse part at each timestep, 
        # a dictionary is created to store previously computed values of the transverse profile.
        # If a new r coordinate is encountered, it is added to the dictionary with the 
        # corresponding value of the transverse profile. 
        # This makes the laser injection quicker, especially for high order_N. 
        spatial_envelope_at_xmin = {}
        def envelope_profile(r,t):
            if np.ndim(r) > 0:
                # call with arrays (e.g. Smilei's test of the profile at startup): no caching
                return circular_flattened_Gaussian_beamAM(0.,r)*(np.vectorize(time_envelope)(t))
            if r not in spatial_envelope_at_xmin:
                # first time this r is met: compute it and store it
                spatial_envelope_at_xmin[r] = circular_flattened_Gaussian_beamAM(0.,r)
            return spatial_envelope_at_xmin[r]*time_envelope(t)

    # Create Laser Envelope
    LaserEnvelope(
        omega                        = omega,
        envelope_profile             = envelope_profile,
        envelope_solver              = envelope_solver,
        box_side                     = box_side,
        Envelope_boundary_conditions = Envelope_boundary_conditions,
        Env_pml_sigma_parameters     = Env_pml_sigma_parameters,
        Env_pml_kappa_parameters     = Env_pml_kappa_parameters,
        Env_pml_alpha_parameters     = Env_pml_alpha_parameters,
        polarization_phi             = polarization_phi,
        ellipticity                  = ellipticity
    )

# Define the tools for the propagation of a laser profile
try:
    import numpy as np

    _N_LaserOffset = 0

    def LaserOffset(box_side="xmin", space_time_profile=[], offset=0., angle=0., extra_envelope=lambda *a:1.,
            fft_time_window=None, fft_time_step=None, keep_n_strongest_modes=100,
            number_of_processes=None, file=None):
        global _N_LaserOffset

        file_ = file or ('LaserOffset'+str(_N_LaserOffset)+'.h5')

        L = Laser(
            box_side = box_side,
            file = file_,
        )

        L._offset = offset
        L._extra_envelope = extra_envelope
        L._profiles = space_time_profile
        L._fft_time_window = fft_time_window or Main.simulation_time
        L._fft_time_step = fft_time_step or Main.timestep
        L._keep_n_strongest_modes = keep_n_strongest_modes
        L._angle = angle
        L._number_of_processes = number_of_processes
        if file:
            if not os.path.exists(file):
                raise Exception("File not found or not accessible: "+file)
            L._propagate = False
        else:
            L._propagate = True

        _N_LaserOffset += 1

except:

    def LaserOffset(box_side="xmin", space_time_profile=[], offset=0., fft_time_window=None, extra_envelope=lambda *a:1., keep_n_strongest_modes=100, angle=0., number_of_processes=None, file=None):
        L = Laser(
            box_side = box_side,
            file = "none",
            time_envelope = extra_envelope
        )
        print("WARNING: LaserOffset unavailable because numpy was not found")


def _read_lasy_envelope_file(filename, omega0_SI, laser_creator_name, envelope_field_if_not_specified):

    # Reads the laser envelope stored in a LASY HDF5 file (openPMD, thetaMode geometry, iteration 0)
    # and checks its metadata, following the openPMD LaserEnvelope extension. Returns:
    #   envelope_data  : complex array (azimuthal components, t, r), in the openPMD/LASY mode ordering,
    #                    containing the electric field envelope in V/m or the normalized vector potential envelope
    #   envelope_field : "electric_field" or "normalized_vector_potential"
    #   time_step_SI, radial_step_SI : grid spacing of the file, in s and m
    #   polarization   : normalized complex polarization vector, (x_lasy, y_lasy) = (y_Smilei, z_Smilei)
    #   omega0_SI      : laser angular frequency in rad/s, from the argument and/or the file
    # envelope_field_if_not_specified is the field assumed when neither envelopeField nor unitDimension are present.

    import h5py
    import numpy as np

    def attribute_as_string(attribute_value):
        if isinstance(attribute_value, (bytes, np.bytes_)):
            return attribute_value.decode()
        return str(attribute_value)

    with h5py.File(filename, mode='r') as f:
        dset              = f['data']['0']['meshes']['laserEnvelope']
        envelope_data     = np.asarray(dset[:,:,:], dtype=np.complex128)
        mesh_attributes   = dict(dset.attrs)
        series_attributes = dict(f.attrs)

    # Physical quantity stored in the file
    allowed_envelope_fields             = ("electric_field", "normalized_vector_potential")
    electric_field_unit_dimension       = np.array([1., 1., -3., -1., 0., 0., 0.]) # V/m = kg m / (A s^3)
    dimensionless_unit_dimension        = np.zeros(7)

    # envelopeField is read from the mesh record, or from the series if absent there
    envelope_field_attribute            = mesh_attributes.get("envelopeField", series_attributes.get("envelopeField", None))
    if envelope_field_attribute is not None:
        envelope_field_attribute        = attribute_as_string(envelope_field_attribute)
        if envelope_field_attribute not in allowed_envelope_fields:
            raise Exception("%s: unknown envelopeField = '%s' in the LASY file, it must be 'electric_field' or 'normalized_vector_potential'"
                            % (laser_creator_name, envelope_field_attribute))

    # Field deduced from unitDimension, if present: it must be V/m or dimensionless
    envelope_field_from_unit_dimension  = None
    if "unitDimension" in mesh_attributes:
        unit_dimension                  = np.asarray(mesh_attributes["unitDimension"], dtype=float).ravel()
        if unit_dimension.shape == (7,) and np.allclose(unit_dimension, electric_field_unit_dimension, rtol=0., atol=1e-12):
            envelope_field_from_unit_dimension = "electric_field"
        elif unit_dimension.shape == (7,) and np.allclose(unit_dimension, dimensionless_unit_dimension, rtol=0., atol=1e-12):
            envelope_field_from_unit_dimension = "normalized_vector_potential"
        else:
            raise Exception("%s: the unitDimension %s of the LASY file is neither V/m (electric field) nor dimensionless (normalized vector potential)"
                            % (laser_creator_name, str(unit_dimension)))

    if envelope_field_attribute is not None:
        if (envelope_field_from_unit_dimension is not None) and (envelope_field_from_unit_dimension != envelope_field_attribute):
            raise Exception("%s: inconsistent LASY file, envelopeField = '%s' but its unitDimension corresponds to '%s'"
                            % (laser_creator_name, envelope_field_attribute, envelope_field_from_unit_dimension))
        envelope_field                  = envelope_field_attribute
    elif envelope_field_from_unit_dimension is not None:
        envelope_field                  = envelope_field_from_unit_dimension
        print("WARNING: %s: envelopeField is not specified in the LASY file, from its unitDimension the envelope is interpreted as '%s'"
              % (laser_creator_name, envelope_field))
    else:
        envelope_field                  = envelope_field_if_not_specified
        print("WARNING: %s: neither envelopeField nor unitDimension are specified in the LASY file, the envelope is interpreted as '%s'"
              % (laser_creator_name, envelope_field))

    # Units of the field: the electric field must be in V/m, the normalized vector potential is dimensionless
    if "unitSI" in mesh_attributes:
        unit_SI                         = float(mesh_attributes["unitSI"])
        if abs(unit_SI - 1.) > 1e-12:
            raise Exception("%s: the LASY file has unitSI = %e, but the envelope must be stored in V/m (electric field) or be dimensionless (normalized vector potential), i.e. with unitSI = 1. Please convert the file."
                            % (laser_creator_name, unit_SI))

    # Sanity check: a normalized vector potential this large is probably an electric field in V/m
    if envelope_field == "normalized_vector_potential":
        peak_of_envelope                = np.max(np.abs(envelope_data))
        if peak_of_envelope > 1e3:
            print("WARNING: %s: the peak of the normalized vector potential envelope in the LASY file is %e: the file may actually contain an electric field in V/m"
                  % (laser_creator_name, peak_of_envelope))

    # Grid spacing in s and m: gridUnitSI absent or equal to 1, or one factor per axis (openPMD 2.0)
    if "gridSpacing" not in mesh_attributes:
        raise Exception("%s: gridSpacing is not specified in the LASY file" % laser_creator_name)
    grid_unit_SI                        = np.asarray(mesh_attributes.get("gridUnitSI", 1.), dtype=float)
    if grid_unit_SI.ndim == 0:
        if abs(float(grid_unit_SI) - 1.) > 1e-12:
            raise Exception("%s: the LASY file has a single gridUnitSI = %e for its time and radial axes: please convert the grid of the file to s and m (gridUnitSI = 1)"
                            % (laser_creator_name, float(grid_unit_SI)))
        grid_unit_SI_per_axis           = np.ones(2)
    else:
        grid_unit_SI_per_axis           = grid_unit_SI.ravel()
        if grid_unit_SI_per_axis.size != 2:
            raise Exception("%s: the gridUnitSI of the LASY file must have one value for each of its 2 axes (t, r)" % laser_creator_name)
    time_step_SI, radial_step_SI        = np.asarray(mesh_attributes["gridSpacing"], dtype=float).ravel() * grid_unit_SI_per_axis

    # Polarization, normalized keeping its phases (which contain the polarization state and the CEP)
    polarization                        = np.asarray(mesh_attributes.get("polarization", np.array([1., 0.])), dtype=np.complex128).ravel()
    polarization_norm                   = np.sqrt(np.sum(np.abs(polarization)**2))
    if polarization_norm == 0.:
        raise Exception("%s: the polarization vector of the LASY file is zero" % laser_creator_name)
    if abs(polarization_norm - 1.) > 1e-6:
        print("WARNING: %s: the polarization vector of the LASY file has modulus %e, it is normalized to 1"
              % (laser_creator_name, polarization_norm))
    polarization                        = polarization / polarization_norm

    # Laser angular frequency: from the argument and/or the file, which must agree if both are present
    if "angularFrequency" in mesh_attributes:
        omega0_SI_lasy                  = float(mesh_attributes["angularFrequency"])
    else:
        omega0_SI_lasy                  = None
    if (omega0_SI is None) and (omega0_SI_lasy is None):
        raise Exception("%s: the laser angular frequency is neither given as omega0_SI nor specified as angularFrequency in the LASY file"
                        % laser_creator_name)
    elif omega0_SI is None:
        omega0_SI                       = omega0_SI_lasy
    elif omega0_SI_lasy is not None:
        if abs(omega0_SI_lasy - omega0_SI) > 1e-6 * abs(omega0_SI):
            raise Exception("%s: omega0_SI = %e rad/s differs from the angularFrequency = %e rad/s of the LASY file"
                            % (laser_creator_name, omega0_SI, omega0_SI_lasy))
 
    return envelope_data, envelope_field, time_step_SI, radial_step_SI, polarization, omega0_SI

def LaserFromLasyAM(filename, N_time=None, omega0_SI=None, box_side="xmin"):
    import scipy.constants as cst
    import numpy as np
    print("\nWARNING: LaserFromLasyAM: LASY lasers are stored in SI units.")
    print("For the conversion to adimensional units in Smilei,")
    print("reference_angular_frequency_SI = ",Main.reference_angular_frequency_SI," rad/s")
    print("is used, set in the Main block. ")
    print("This angular frequency corresponds to a wavelength = ",cst.c/Main.reference_angular_frequency_SI*2*np.pi," m.")
    print("If reference_angular_frequency_SI not specified in the Main block,")
    print("the default value is used.\n")
    reference_frequency_SI = Main.reference_angular_frequency_SI

    #Reads a Lasy HDF5 file and returns a Smilei Laser object with azimuthal modes.

    # Transverse (radial) grid of the simulation box, already computed by Main
    # from two of grid_length, cell_length, number_of_cells
    Ltrans = Main.grid_length[1]
    dtrans = Main.cell_length[1]
    ntrans = Main.number_of_cells[1]
    # Number of azimuthal modes of the simulation
    Nm     = Main.number_of_AM
    # Timestep of the simulation (also when it is set through timestep_over_CFL)
    dt     = Main.timestep

    from scipy.interpolate import RegularGridInterpolator
    # Load data and check the metadata; the envelope is the electric field (V/m) or the normalized vector potential.
    # Polarization of E in the lasy transverse plane (x_lasy, y_lasy) = (y_Smilei, z_Smilei), possibly complex, normalized
    data, lasy_envelope_field, datadt, datadr, polarization, omega0_SI = _read_lasy_envelope_file(
        filename, omega0_SI, "LaserFromLasyAM", envelope_field_if_not_specified = "electric_field")

    ncomp, datant, datanr = data.shape
    # The theta grid must resolve, without aliasing, the lasy modes shifted by +-1
    # by the projection on Br, Btheta, and the Nm modes requested by Smilei
    n_modes_lasy = (ncomp + 1) // 2
    datantheta   = 2 * max(n_modes_lasy, Nm) + 1
    datadtheta   = (2*np.pi/datantheta)

    # Normalization: all lengths, times and fields in Smilei units, i.e. of reference_frequency_SI
    omega_ratio = omega0_SI / reference_frequency_SI
    onel = cst.c / reference_frequency_SI
    onet = 1. / reference_frequency_SI
    oneB = cst.m_e*reference_frequency_SI/cst.e #Field
    onen = cst.epsilon_0*cst.m_e*reference_frequency_SI**2/cst.e**2 #Density

    datadt  /= onet
    datadr  /= onel

    # By default, the laser is injected during the whole time axis of the LASY file (from t = 0 to its last point)
    if N_time is None:
        N_time = int(np.ceil((datant - 1) * datadt / dt))

    if lasy_envelope_field == "electric_field":
        # Envelope of the normalized magnetic field, B = E/c
        dataB   = data / cst.c / oneB
    else:
        # Envelope of the normalized electric field from the one of the normalized vector potential,
        #   E_envelope = -(d/dt - i*omega) A_envelope
        # (with A = Re[A_envelope*exp(i*omega*(x-t))], E = -dA/dt; see e.g. Eq. B1 of
        # F. Massimo et al., time-averaged ponderomotive approximation in a Lorentz boosted frame),
        # with second order centered finite differences in time (second order one-sided at the ends of the time axis).
        # In normalized units the magnetic field envelope is equal to the electric field one.
        dataB   = 1j * omega_ratio * data - np.gradient(data, datadt, axis=1, edge_order=2)

    datatheta= np.linspace(0, 2 * np.pi,datantheta , endpoint=False)
    datat    = np.arange(datant) * datadt
    datar    = np.arange(datanr) * datadr

    ### Lasy mode reconstruction according to the way modes are stored in h5 files
    def reconstruct_rt_field_lasy(data, t_index, theta_grid):

        ncomp, _, Nr = data.shape
        n_theta = len(theta_grid)

        E_rt = np.zeros((n_theta, Nr), dtype=np.complex128)

        # m = 0
        E_rt += data[0, t_index][None, :]

        # higher modes
        m = 1
        idx = 1
        while idx + 1 < ncomp:
            C_m = data[idx, t_index]
            S_m = data[idx + 1, t_index]

            E_rt += (
                C_m[None, :] * np.cos(m * theta_grid[:, None]) +
                S_m[None, :] * np.sin(m * theta_grid[:, None])
            )

            m += 1
            idx += 2

        return E_rt

    #Complex envelope interpolator (scalar envelope, the polarization is applied later)
    B_theta=np.zeros((datantheta,datant,datanr), dtype=np.complex128)

    for i in range(datant):
        B_theta[:,i,:]=reconstruct_rt_field_lasy(dataB, t_index=i, theta_grid=datatheta)

    B_interp = RegularGridInterpolator((datatheta,datat, datar),B_theta)

    def B_envelope(theta, t, r):
        theta = np.asarray(theta)
        t = np.asarray(t)
        r = np.asarray(r)

        # Create a mask for valid entries  for the interpolation to happen only inside the mask
        valid_mask = (
            (theta >= datatheta[0]) & (theta <= datatheta[-1]) &
            (t >= datat[0]) & (t <= datat[-1]) &
            (r >= datar[0]) & (r <= datar[-1])
        )

        # Create output array initialized to zero (complex)
        result = np.zeros_like(theta, dtype=np.complex128)

        # Apply interpolation only where valid
        if np.any(valid_mask):
            points = np.stack((theta[valid_mask], t[valid_mask], r[valid_mask]), axis=-1)
            result[valid_mask] = B_interp(points)

        return result

    # B = x_hat cross E / c, with E = (Ey, Ez) = envelope * (polarization[0], polarization[1])
    def get_laser_Br_Bt(By, Bz, theta):
        Br =  By*np.cos(theta) + Bz*np.sin(theta)
        Bt = -By*np.sin(theta) + Bz*np.cos(theta)
        return (Br, Bt)

    def get_laser_decomposed(Br_laser,Bt_laser ):
        Br_m_3d = np.fft.ifft(Br_laser, axis=0)
        Bt_m_3d = np.fft.ifft(Bt_laser, axis=0)
        return(Br_m_3d, Bt_m_3d )

    # 4. Decompose onto Simulation Grid
    simtheta=datatheta
    simt = np.linspace(dt/2, N_time*dt+dt/2, N_time+1)
    simr = np.linspace(0, Ltrans+2*dtrans+dtrans/2, (ntrans+3)*2)

    tt, xt, yr = np.meshgrid(datatheta, simt, simr, indexing="ij")
    #Reconstruction of the data on the simulation grid
    simgrid_b  = B_envelope(tt,xt,yr)
    simgrid_by = -polarization[1] * simgrid_b
    simgrid_bz =  polarization[0] * simgrid_b

    #From By and Bz get Br and Bt on the polar mesh
    Br_laserreal, Bt_laserreal = get_laser_Br_Bt(simgrid_by.real, simgrid_bz.real, tt)
    Br_laserimag, Bt_laserimag = get_laser_Br_Bt(simgrid_by.imag, simgrid_bz.imag, tt)
    #Decompose Br and Bt into azimuthal modes
    Br_mreal, Bt_mreal =get_laser_decomposed(Br_laserreal,Bt_laserreal)
    Br_mimag, Bt_mimag =get_laser_decomposed(Br_laserimag,Bt_laserimag)

    #Reconstruct Brreal and Btreal per modes as in the code (modes > 0 are doubled),
    #Nm is the numver of AM modes
    Brreal=np.zeros((Nm,len(simt),len(simr)), dtype='complex')
    Btreal=np.zeros((Nm,len(simt),len(simr)), dtype='complex')
    Brreal[0,:,:]=Br_mreal[0,:,:]
    Brreal[1:Nm,:,:]=2*Br_mreal[1:Nm,:,:]
    Btreal[0,:,:]=Bt_mreal[0,:,:]
    Btreal[1:Nm,:,:]=2*Bt_mreal[1:Nm,:,:]

    #Reconstruct Brimag and Btimag per modes as in the code (modes > 0 are doubled)
    Brimag=np.zeros((Nm,len(simt),len(simr)), dtype='complex')
    Btimag=np.zeros((Nm,len(simt),len(simr)), dtype='complex')
    Brimag[0,:,:]=Br_mimag[0,:,:]
    Brimag[1:Nm,:,:]=2*Br_mimag[1:Nm,:,:]
    Btimag[0,:,:]=Bt_mimag[0,:,:]
    Btimag[1:Nm,:,:]=2*Bt_mimag[1:Nm,:,:]

    n_r_sim = len(simr)

    def build_mode_functions(Brreal, Brimag, Btreal, Btimag, Nm, dt, dtrans, N_time):

        mode_functions = []

        for m in range(Nm):

            def make_Br(m):

                def Br_mode(r, t):
                    it = round(t/dt - 0.5)
                    ir = round(2*r/dtrans)
                    # outside the precomputed time window or radial range the field is zero
                    if 0 <= t < N_time * dt and 0 <= ir < n_r_sim:

                        return np.complex128(
                            Brreal[m, it, ir] * np.cos(omega_ratio*t) +
                            Brimag[m, it, ir] * np.sin(omega_ratio*t)
                        )
                    else:
                        return 0j

                return Br_mode

            def make_Bt(m):

                def Bt_mode(r, t):
                    it = round(t/dt - 0.5)
                    ir = round(2*r/dtrans)
                    # outside the precomputed time window or radial range the field is zero
                    if 0 <= t < N_time * dt and 0 <= ir < n_r_sim:

                        return np.complex128(
                            Btreal[m, it, ir] * np.cos(omega_ratio*t) +
                            Btimag[m, it, ir] * np.sin(omega_ratio*t)
                        )
                    else:
                        return 0j

                return Bt_mode

            mode_functions.append(make_Br(m))
            mode_functions.append(make_Bt(m))

        return mode_functions


    mode_functions = build_mode_functions(
        Brreal,
        Brimag,
        Btreal,
        Btimag,
        Nm,
        dt,
        dtrans,
        N_time
    )

    Laser(
        box_side         = box_side,
        space_time_profile_AM =  mode_functions
    )

def LaserLaguerreGaussianAM( box_side="xmin", omega=1., focus=None, waist=3., coefficients=None,
        polarization_phi=0., ellipticity=0., time_envelope=tconstant(), phase_offset=0.):
    # This laser profile implements the laser initialization through a Laguerre-Gauss mode decomposition
    # in AMcylindrical geometry, following the method in section VII of F. Massimo et al., Phys. Rev. E (2026) (adapted to take into account a complex time profile).
    # The user provides the coefficients for the Laguerre-Gauss modes (which should already be in normalized units)
    # and the time_envelope (which can be complex) of the laser pulse.
    # Note that the power of each Laguerre-Gauss mode defined in this profile along a transverse plane is normalized to 1,
    # therefore the user must provide the coefficients and the time envelope already scaled to
    # yield the desired energy (see Eqs. 43, 44 of that section).
    import numpy as np
    import scipy.special as sp
    global Main
    assert len(Main)==1, "LaserLaguerreGaussianAM profile has been defined before `Main()`"
    assert box_side == "xmin", "LaserLaguerreGaussianAM: currently only box_side=`xmin` is supported."
    assert len(focus)==1, "LaserLaguerreGaussianAM: focus must be a list of length 1."
    assert coefficients is not None, "LaserLaguerreGaussianAM: the coefficients of the Laguerre-Gauss modes must be given."

    # Coefficients C_pl of the Laguerre-Gauss (LG) modes, in normalized units:
    # the sum of C_pl * LG^pl(x,r,theta), with the LG modes normalized to 1 (integral of |LG^pl|^2 r dr dtheta = 1)
    # and the lengths in normalized units, gives the transverse electric field in units of m_e*omega_r*c/e.
    # They are given as a dictionary {(p, l): C_pl}, with p>=0 the radial index and l the azimuthal index of each mode.
    assert isinstance(coefficients, dict), (
    "LaserLaguerreGaussianAM: coefficients must be a dictionary {(p, l): C_pl}.")
    # Group the non-zero coefficients by azimuthal index l: for each l, the list of the (p, C_pl) of the modes with that l
    p_indices_with_same_l = {}
    for (p, l), coefficient in coefficients.items():
        assert int(p) == p and int(l) == l and p >= 0, (
        "LaserLaguerreGaussianAM: the keys of coefficients must be (p, l), with integers p>=0 and l.")
        if coefficient != 0.:
            p_indices_with_same_l.setdefault(int(l), []).append( (int(p), complex(coefficient)) )
    assert len(p_indices_with_same_l) > 0, "LaserLaguerreGaussianAM: at least one coefficient must be non-zero."
    # Azimuthal indices l of the LG modes that have at least one non-zero coefficient
    l_values = sorted(p_indices_with_same_l)

    # Polarization: complex amplitudes of the By and Bz components of the transverse magnetic field
    # (same convention as LaserCircularFlattenedGaussianAM)
    [dephasing, amplitudeY, amplitudeZ] = transformPolarization(polarization_phi, ellipticity)
    complex_amplitude_By = amplitudeZ * np.exp(1j*dephasing)
    complex_amplitude_Bz = amplitudeY

    # Waist, Rayleigh length and the terms that depend only on x, computed at the injection plane x=0
    x_R              = omega * waist**2/2.
    x                = 0.
    # LG mode waist at x
    w                = waist * np.sqrt(1 + ((x-focus[0]) /x_R)**2)
    # LG mode Gouy phase argument at x, to multiply by the mode factor (2p+|l|+1)
    Gouy_phase_arg   = np.arctan2((x-focus[0]),x_R)
    # LG mode curved wavefront at x
    one_ov_R         = (x - focus[0]) / ((x - focus[0])**2 + x_R**2)

    # Generalized Laguerre polynomials L_p^|l|(x), p = 0, ..., max_index_p_of_l, through recursion relations
    def generalized_Laguerre_polynomials(x, abs_l, max_index_p_of_l):
        L = np.empty((max_index_p_of_l+1,) + np.shape(x), dtype=float)
        for p in range(0, max_index_p_of_l+1):
            if p==0:
                L[p] = 1.
            elif p==1:
                L[p] = 1. + abs_l - x
            else:
                L[p] = (((2*p - 1 + abs_l) - x) * L[p-1] - (p - 1 + abs_l) * L[p-2]) / p
        return L

    # Radial part U_l(r) at x=0 of the sum over p of C_pl LG^pl(x,r,theta), for each l (without the factor exp(i l theta)).
    # Returns an array of shape (len(l_values),) + shape of r
    def radial_fields_at_xmin(r):
        r                = np.atleast_1d(np.abs(np.asarray(r, dtype=float)))
        curved_phase_r   = np.exp(1j * omega * r**2 * one_ov_R / 2 )
        exp_along_r      = np.exp(-r**2 / w**2)
        r_sq_scaled      = 2 * r**2 / w**2
        fields           = np.zeros((len(l_values),) + r.shape, dtype=complex)
        for index_l, l in enumerate(l_values):
            abs_l            = abs(l)
            max_index_p_of_l = max(p for p, coefficient in p_indices_with_same_l[l])
            # Laguerre polynomials only where the Gaussian has not underflown to zero
            mask             = exp_along_r > 0.
            L                = np.zeros((max_index_p_of_l+1,) + r.shape, dtype=float)
            if np.any(mask):
                L[:, mask] = generalized_Laguerre_polynomials(r_sq_scaled[mask], abs_l, max_index_p_of_l)
                L          = np.nan_to_num(L,nan=0.0,posinf=0.0,neginf=0.0)
            sum_over_p = np.zeros(r.shape, dtype=complex)
            for p, coefficient in p_indices_with_same_l[l]:
                # normalization of the LG mode, sqrt(2 p!/(pi (p+|l|)!)), computed in log scale to avoid overflow
                normalization_factor_pl = np.exp( 0.5*(np.log(2./np.pi) + sp.gammaln(p+1) - sp.gammaln(p+abs_l+1)) )
                sum_over_p      += coefficient * normalization_factor_pl * L[p] * np.exp(-1j*(2*p+abs_l+1.)*Gouy_phase_arg)
            # Multiply by the part in common for all p
            fields[index_l] = sum_over_p * (1./w) * (np.sqrt(2)*r/w)**abs_l * exp_along_r * curved_phase_r
        return fields

    # Decomposition in azimuthal modes m, where each field is sum_m Re[ F^m exp(-i m theta) ].
    # A LG mode of index l gives a transverse magnetic field B = Re[ u_l exp(i l theta) (By_amp e_y + Bz_amp e_z) ],
    # with u_l = U_l(r) * time_factor_T(t). Its cylindrical components are
    #   Br     = By cos(theta) + Bz sin(theta)
    #          = Re[ u_l ( beta_plus_r     exp(i(l+1)theta) + beta_minus_r     exp(i(l-1)theta) ) ]
    #   Btheta = -By sin(theta) + Bz cos(theta)
    #          = Re[ u_l ( beta_plus_theta exp(i(l+1)theta) + beta_minus_theta exp(i(l-1)theta) ) ]
    # with the polarization factors
    #   beta_plus_r     = (By_amp - i Bz_amp)/2, beta_minus_r     = (By_amp + i Bz_amp)/2,
    #   beta_plus_theta = (Bz_amp + i By_amp)/2, beta_minus_theta = (Bz_amp - i By_amp)/2.
    # The term in exp(i(l+1)theta) contributes to the mode m=|l+1|, the term in exp(i(l-1)theta) to the mode m=|l-1|.
    # A term Re[ c exp(i (l+-1) theta) ] contributes with c if l+-1<0, with conj(c) if l+-1>0
    # (since Re[c exp(i (l+-1) theta)] = Re[conj(c) exp(-i (l+-1) theta)]).
    # For l+-1=0 both choices give the same physical field (only the real part of the mode m=0 matters):
    # as in the article, conj(c) is used for l>0 and c for l<0.
    # For a linear polarization along y this gives Eqs. 40-42 of the article on the cylindrical GSA-MD (Phys. Rev. E).
    beta_plus_r      = (complex_amplitude_By - 1j*complex_amplitude_Bz)/2.
    beta_minus_r     = (complex_amplitude_By + 1j*complex_amplitude_Bz)/2.
    beta_plus_theta  = (complex_amplitude_Bz + 1j*complex_amplitude_By)/2.
    beta_minus_theta = (complex_amplitude_Bz - 1j*complex_amplitude_By)/2.
    Br_terms_of_mode = { m: [] for m in range(Main.number_of_AM) }
    Bt_terms_of_mode = { m: [] for m in range(Main.number_of_AM) }
    missing_modes    = set()
    for index_l, l in enumerate(l_values):
        # Term in exp(i(l+1)theta)
        l_plus_1      = l+1
        m             = abs(l_plus_1)
        if m >= Main.number_of_AM:
            missing_modes.add(m)
        elif m == 0:
            Br_terms_of_mode[m].append( (index_l, beta_plus_r/2.    , False) )
            Br_terms_of_mode[m].append( (index_l, beta_plus_r/2.    , True ) )
            Bt_terms_of_mode[m].append( (index_l, beta_plus_theta/2., False) )
            Bt_terms_of_mode[m].append( (index_l, beta_plus_theta/2., True ) )
        else:
            use_conjugate = (l_plus_1 > 0)
            Br_terms_of_mode[m].append( (index_l, beta_plus_r       , use_conjugate) )
            Bt_terms_of_mode[m].append( (index_l, beta_plus_theta   , use_conjugate) )
        # Term in exp(i(l-1)theta)
        l_minus_1     = l-1
        m             = abs(l_minus_1)
        if m >= Main.number_of_AM:
            missing_modes.add(m)
        elif m == 0:
            Br_terms_of_mode[m].append( (index_l, beta_minus_r/2.    , False) )
            Br_terms_of_mode[m].append( (index_l, beta_minus_r/2.    , True ) )
            Bt_terms_of_mode[m].append( (index_l, beta_minus_theta/2., False) )
            Bt_terms_of_mode[m].append( (index_l, beta_minus_theta/2., True ) )
        else:
            use_conjugate = (l_minus_1 > 0)
            Br_terms_of_mode[m].append( (index_l, beta_minus_r       , use_conjugate) )
            Bt_terms_of_mode[m].append( (index_l, beta_minus_theta   , use_conjugate) )
    if len(missing_modes) > 0:
        print("WARNING: LaserLaguerreGaussianAM: the LG modes with |l| up to "+str(max(abs(l) for l in l_values))
              +" need number_of_AM >= "+str(max(missing_modes)+1)+": their contributions to the azimuthal modes "
              +str(sorted(missing_modes))+" are neglected.")

    # List of the terms of each function of space_time_profile_AM: Br and Bt for each mode m
    terms_of_function = []
    for m in range(Main.number_of_AM):
        terms_of_function.append( Br_terms_of_mode[m] )
        terms_of_function.append( Bt_terms_of_mode[m] )

    # Since u_l = U_l(r) * time_factor_T(t), with the time factor time_factor_T = time_envelope * exp(-i omega t) * exp(-i phase_offset),
    # each function of space_time_profile_AM (Br or Btheta of the mode m) can be written as
    #   C_m_T(r) * time_factor_T(t) + C_m_T_conjugate(r) * conj(time_factor_T(t)),
    # where C_m_T is the sum of the terms entering the mode m without conjugate,
    # and C_m_T_conjugate is the conjugate of the sum of the terms entering the mode m with conjugate.
    # Both are needed, since time_factor_T is complex.
    # Given the U_l(r) (one for each l), compute C_m_T and C_m_T_conjugate for each function
    def C_m_T_and_C_m_T_conjugate_of_all_functions(U_l):
        C_m_T_and_C_m_T_conjugate = []
        for terms in terms_of_function:
            C_m_T           = 0j
            C_m_T_conjugate = 0j
            for index_l, beta, use_conjugate in terms:
                if use_conjugate:
                    C_m_T_conjugate = C_m_T_conjugate + np.conj(beta * U_l[index_l])
                else:
                    C_m_T           = C_m_T           + beta * U_l[index_l]
            C_m_T_and_C_m_T_conjugate.append( (C_m_T, C_m_T_conjugate) )
        return C_m_T_and_C_m_T_conjugate

    # At xmin, the transverse part is multiplied by the time factor.
    # To avoid recalculating the transverse part at each timestep,
    # a dictionary is created to store previously computed values of the transverse profile.
    # If a new r coordinate is encountered, C_m_T and C_m_T_conjugate of all the functions of space_time_profile_AM
    # are computed for that r and added to the dictionary (as Python complex numbers, quicker to multiply).
    # Br and Bt are computed on different radial grids (primal and dual):
    # their r coordinates are simply different entries of the dictionary.
    # This makes the laser injection quicker, especially for many LG modes.
    C_m_T_and_C_m_T_conjugate_at_xmin_dictionary = {}
    def C_m_T_and_C_m_T_conjugate_at_xmin(r):
        if r not in C_m_T_and_C_m_T_conjugate_at_xmin_dictionary:
            # first time this r is met: compute it and store it
            U_l = radial_fields_at_xmin(r)[:, 0]
            C_m_T_and_C_m_T_conjugate_at_xmin_dictionary[r] = [ (complex(C_m_T), complex(C_m_T_conjugate))
                for C_m_T, C_m_T_conjugate in C_m_T_and_C_m_T_conjugate_of_all_functions(U_l) ]
        return C_m_T_and_C_m_T_conjugate_at_xmin_dictionary[r]

    # All the functions of space_time_profile_AM are evaluated at the same time t during a timestep:
    # the time factor is computed only when t changes, and used for all r and all modes.
    # The time t is stored with it, to know when it changes;
    # they are stored together in a tuple, replaced in a single assignment.
    last_time_and_time_factor_T = [ (None, 0j) ]
    def time_factor_T_at(t):
        last_time, time_factor_T = last_time_and_time_factor_T[0]
        if t != last_time:
            time_factor_T                  = complex( time_envelope(t) * np.exp(-1j*omega*t) * np.exp(-1j*phase_offset) )
            last_time_and_time_factor_T[0] = (t, time_factor_T)
        return time_factor_T

    # Define the functions of space_time_profile_AM
    def make_function(index_function):
        if len(terms_of_function[index_function]) == 0:
            return lambda r,t: 0j
        def function(r,t):
            if isinstance(r, np.ndarray) or isinstance(t, np.ndarray):
                # call with arrays: no caching
                U_l                    = radial_fields_at_xmin(r).reshape((len(l_values),) + np.shape(r))
                C_m_T, C_m_T_conjugate = C_m_T_and_C_m_T_conjugate_of_all_functions(U_l)[index_function]
                time_factor_T          = time_envelope(t) * np.exp(-1j*omega*t) * np.exp(-1j*phase_offset)
                return C_m_T * time_factor_T + C_m_T_conjugate * np.conj(time_factor_T)
            C_m_T, C_m_T_conjugate = C_m_T_and_C_m_T_conjugate_at_xmin(r)[index_function]
            time_factor_T          = time_factor_T_at(t)
            return C_m_T * time_factor_T + C_m_T_conjugate * time_factor_T.conjugate()
        return function

    space_time_profile_AM = [ make_function(index_function) for index_function in range(2*Main.number_of_AM) ]

    Laser(
        box_side              = box_side,
        space_time_profile_AM = space_time_profile_AM
    )

def LaserEnvelopeFromLasyAM(filename, N_time=None, omega0_SI=None,
        envelope_solver = "explicit",box_side="xmin",
        Envelope_boundary_conditions = [["reflective"]],
        Env_pml_sigma_parameters = [[0.90,2],[10.0,2],[10.0,2]],
        Env_pml_kappa_parameters = [[1.00,1.00,2],[1.00,1.00,2],[1.00,1.00,2]],
        Env_pml_alpha_parameters = [[0.90,0.90,1],[0.75,0.75,1],[0.75,0.75,1]]):

    # Reads a Lasy HDF5 file (thetaMode geometry) and creates a LaserEnvelope injected from xmin.
    # Perfect cylindrical symmetry is assumed for the laser envelope: only the first azimuthal mode of the file is used.
    # The laser envelope in the envelope model is the one of the normalized vector potential: if the LASY file contains the
    # normalized vector potential it is used directly. If it contains the electric field the vector potential
    # is obtained by integrating in time the relation between the two envelopes (see below).
    # In both cases there is no carrier oscillation.

    import numpy as np
    import scipy.constants as cst
    from scipy.interpolate import RegularGridInterpolator

    if box_side != "xmin":
        print("LaserEnvelopeFromLasyAM error: currently only box_side = 'xmin' is supported.")

    print("\nWARNING: LaserEnvelopeFromLasyAM: LASY lasers are stored in SI units.")
    print("For the conversion to adimensional units in Smilei,")
    print("reference_angular_frequency_SI = ",Main.reference_angular_frequency_SI," rad/s")
    print("is used, set in the Main block. ")
    print("This angular frequency corresponds to a wavelength = ",cst.c/Main.reference_angular_frequency_SI*2*np.pi," m.")
    print("If reference_angular_frequency_SI not specified in the Main block,")
    print("the default value is used.\n")
    reference_frequency_SI = Main.reference_angular_frequency_SI

    # Grid of the simulation, already computed by Main
    Ltrans = Main.grid_length[1]
    dtrans = Main.cell_length[1]
    ntrans = Main.number_of_cells[1]
    dt     = Main.timestep

    # Load data and check the metadata; the envelope is the electric field (V/m) or the normalized vector potential.
    # Polarization of E in the lasy transverse plane (x_lasy, y_lasy) = (y_Smilei, z_Smilei), possibly complex, normalized
    data, lasy_envelope_field, datadt, datadr, polarization, omega0_SI = _read_lasy_envelope_file(
        filename, omega0_SI, "LaserEnvelopeFromLasyAM", envelope_field_if_not_specified = "normalized_vector_potential")

    ncomp, datant, datanr = data.shape
    # Only the first azimuthal mode of the file is kept
    if ncomp > 1:
        print("WARNING: LaserEnvelopeFromLasyAM: the LASY file contains %d azimuthal modes, only the first one will be used (perfect cylindrical symmetry is assumed for the laser envelope)"
              % ((ncomp + 1) // 2))

    # Polarization: the envelope model supports only linear (ellipticity = 0) or circular (ellipticity = 1) polarization
    # Global phase of a linear polarization p = exp(i*alpha)*(cos(phi), sin(phi))
    polarization_global_phase = 0.5 * np.angle(polarization[0]**2 + polarization[1]**2)
    polarization_real   = polarization * np.exp(-1j * polarization_global_phase)
    if np.max(np.abs(polarization_real.imag)) < 1e-6:
        # Linear polarization: the envelope is the vector potential along the polarization direction
        ellipticity         = 0.
        polarization_phi    = np.arctan2(polarization_real[1].real, polarization_real[0].real)
        polarization_factor = np.exp(1j * polarization_global_phase)
    elif abs(abs(polarization[0]) - abs(polarization[1])) < 1e-6 and abs(np.real(polarization[0] * np.conj(polarization[1]))) < 1e-6:
        # Circular polarization: the envelope is the vector potential of each component, i.e. of the one along y
        ellipticity         = 1.
        polarization_phi    = 0.
        polarization_factor = polarization[0]
    else:
        raise Exception("LaserEnvelopeFromLasyAM: the polarization %s of the LASY file is neither linear nor circular" % str(polarization))

    # Normalization: all lengths, times and fields in Smilei units, i.e. of reference_frequency_SI
    omega_ratio = omega0_SI / reference_frequency_SI
    onel        = cst.c / reference_frequency_SI
    onet        = 1. / reference_frequency_SI
    oneE        = cst.m_e * cst.c * reference_frequency_SI / cst.e # Field

    datadt     /= onet
    datadr     /= onel
    datat       = np.arange(datant) * datadt
    datar       = np.arange(datanr) * datadr

    # By default, the envelope is injected during the whole time axis of the LASY file (from t = 0 to its last point)
    if N_time is None:
        N_time  = int(np.ceil(datat[-1] / dt))

    if lasy_envelope_field == "normalized_vector_potential":
        # Envelope of the normalized vector potential along the polarization, first azimuthal mode of the file
        # (the normalized vector potential e*A/(m_e*c) is the same in lasy and in Smilei, no conversion needed)
        data_A  = data[0] * polarization_factor
    else:
        print("WARNING: LaserEnvelopeFromLasyAM: the LASY file contains the electric field envelope; it is converted to the normalized vector potential envelope by integrating E = -(d/dt - i*omega0) A in time, assuming the laser envelope varies slowly at the start of the lasy time window.")

        # Envelope of the normalized electric field along the polarization, first azimuthal mode of the file
        data_E      = data[0] / oneE * polarization_factor

        # Envelope of the normalized vector potential, from the relation between the envelopes
        #   E_envelope = -(d/dt - i*omega) A_envelope
        # (with A = Re[A_envelope*exp(i*omega*(x-t))], E = -dA/dt; see e.g. Eq. B1 of
        # F. Massimo et al., time-averaged ponderomotive approximation in a Lorentz boosted frame),
        # i.e. dA_envelope/dt = i*omega*A_envelope - E_envelope.
        # It is discretized with centered finite differences at t_(n+1/2) (trapezoidal scheme):
        #   (A_(n+1) - A_n)/dt = i*omega*(A_(n+1) + A_n)/2 - (E_(n+1) + E_n)/2,
        # which gives the explicit update
        #   A_(n+1) = [ (1 + i*omega*dt/2)*A_n - dt*(E_n + E_(n+1))/2 ] / (1 - i*omega*dt/2).
        # The scheme is second order and its amplification factor has modulus 1 for any omega*dt.
        half_i_omega_dt           = 0.5j * omega_ratio * datadt
        one_ov_one_minus_half_i_omega_dt = 1. / (1. - half_i_omega_dt)
        # Initial condition consistent with E_envelope at the start of the lasy time axis (zero if the
        # pulse starts from zero).
        data_A                    = np.zeros_like(data_E)
        data_A[0, :]              = (data_E[0, :] / (1j * omega_ratio)
                                     + (data_E[1, :] - data_E[0, :]) / datadt / (1j * omega_ratio)**2)
        for it in range(datant - 1):
            data_A[it+1, :]       = ((1. + half_i_omega_dt) * data_A[it, :]
                                     - 0.5 * datadt * (data_E[it, :] + data_E[it+1, :])) * one_ov_one_minus_half_i_omega_dt

    # Linear interpolation of the envelope on the times and radii where Smilei evaluates it:
    # t = (k+1/2)*dt for k = -1, ..., N_time-1 (Smilei uses time_dual and time_dual-dt),
    # r = j*dtrans/2 (primal and dual radii; negative radii of the ghost cells are folded, the cylindrically symmetric envelope is even in r)
    simt        = (np.arange(-1, N_time) + 0.5) * dt
    simr        = np.linspace(0, Ltrans+2*dtrans+dtrans/2, (ntrans+3)*2)
    A_interp    = RegularGridInterpolator((datat, datar), data_A, method="linear", bounds_error=False, fill_value=0.)
    tt, rr      = np.meshgrid(simt, simr, indexing="ij")
    A_simgrid   = A_interp(np.stack((tt, rr), axis=-1))

    n_t_sim     = len(simt)
    n_r_sim     = len(simr)

    def envelope_profile(r, t):
        it = round(t/dt - 0.5) + 1
        ir = round(2*abs(r)/dtrans)
        # outside the precomputed time window or radial range the envelope is zero
        if 0 <= it < n_t_sim and t < N_time * dt and ir < n_r_sim:
            return complex(A_simgrid[it, ir])
        else:
            return 0j

    LaserEnvelope(
        omega                        = omega_ratio,
        envelope_profile             = envelope_profile,
        envelope_solver              = envelope_solver,
        box_side                     = box_side,
        Envelope_boundary_conditions = Envelope_boundary_conditions,
        Env_pml_sigma_parameters     = Env_pml_sigma_parameters,
        Env_pml_kappa_parameters     = Env_pml_kappa_parameters,
        Env_pml_alpha_parameters     = Env_pml_alpha_parameters,
        polarization_phi             = polarization_phi,
        ellipticity                  = ellipticity
    )
