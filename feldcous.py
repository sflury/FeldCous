'''
Stats functions for use in analysis of faint signals in the low-count regime

Dependencies:
    numpy >= 1.17
    scipy >= 1.3

Sophia Flury 2021.02.20
Sophia Flury + Claude Opus v5.5 2026.12.16
'''
import warnings
from numpy import (arange,argsort,array,asarray,atleast_1d,concatenate,cumsum,
                   diff,exp,floor,interp,isfinite,log,maximum,minimum,round as
                   npround,sqrt,take_along_axis,where,zeros)
from numpy.random import poisson,rand
from scipy.special import erf,ndtri,gammainc,gammaincc,gammaln,ive,xlogy

def calc_source(gross,bkg,p_det=0.1587,sigma=1.):
    '''
    Name:
        calc_source

    Purpose:
        calculate the confidence intervals on a Poisson source with background
        using Feldman & Cousins if the source is detected, the Poisson CDF of
        the background if it is not, or the Skellam CDF (gross and background
        both Poisson) if gross - bkg > 256. Non-integer gross counts are
        floored for a conservative estimate.

    Arguments:
        :gross (*float*): gross measured counts
        :bkg (*float*): estimated background counts

    Keyword Arguments:
        :p_det (*float*): threshold probability for detection. Default is 0.1587.
        :sigma (*float*): width of the confidence interval in units of normal
                            standard deviations. Default is 1 (68.27%).

    Returns:
        :src (*float*): source counts
        :src_lower (*float*): lower error on source counts (positive)
        :src_upper (*float*): upper error on source counts (positive)

    '''
    # conservative: integer counts only
    gross = gross//1
    # +/- sigma quantiles
    quant = 0.5*(1+erf(array([-sigma,sigma])/sqrt(2)))
    # frequentist: source = gross - bkg
    src = max([gross - bkg,0])
    # bright source: difference of Poisson variates (includes background noise)
    if gross-bkg > 256:
        err_lo,err_hi = skellam_conf_lim(gross,bkg,quant)
        src_err_lower = src-err_lo
        src_err_upper = err_hi-src
    # Feldman Cousins method if detected
    elif calc_det_prob(gross,bkg)[0] < p_det:
        err_lo,err_hi = feldman_cousins(gross,bkg,quant[1]-quant[0])
        src_err_lower = src-max([err_lo[0],0])
        src_err_upper = err_hi[0]-src
    # background CDF for non-detections
    elif bkg > 0:
        err_lo,err_hi = poiss_conf_lim(bkg,quant)
        src_err_lower = bkg-err_lo
        src_err_upper = err_hi-bkg
    # failsafe
    else:
        src_err_lower,src_err_upper = 0.,0.
    return src,src_err_lower,src_err_upper

def calc_conf(gross,bkg,p_conf,p_det=0.1587):
    '''
    Name:
        calc_conf

    Purpose:
        Calculate the confidence intervals on a Poisson source with background
        using Feldman & Cousins if detected, the background Poisson CDF if not,
        or the Skellam CDF (gross and background both Poisson) if
        gross - bkg > 256. Non-integer gross counts are floored for a
        conservative estimate.

    Arguments:
        :gross (*float*): gross measured counts
        :bkg (*float*): estimated background counts
        :p_conf (*float*): probability intervals of the desired confidence intervals
                                (e.g., 0.68 for 1-sigma confidence interval)
    Keyword Arguments:
        :p_det (*float*): threshold probability for detection. Default is 0.1587.

    Returns:
        :conf_lower (*ndarray*): lower confidences on source counts
        :conf_upper (*ndarray*): upper confidences on source counts

    '''
    gross = gross//1
    p_conf = atleast_1d(asarray(p_conf,dtype=float))
    # if large source counts, difference of Poisson (Skellam) variates
    if gross-bkg > 256:
        conf_lower = skellam_conf_lim(gross,bkg,0.5-0.5*p_conf)
        conf_upper = skellam_conf_lim(gross,bkg,0.5+0.5*p_conf)
    # Feldman Cousins method for small counts
    elif calc_det_prob(gross,bkg)[0] < p_det :
        conf_lower,conf_upper = feldman_cousins(gross,bkg,p_conf)
    # CDF method for negative counts and non-detections
    else:
        conf_lower = poiss_conf_lim(bkg,0.5-0.5*p_conf)-bkg
        conf_upper = poiss_conf_lim(bkg,0.5+0.5*p_conf)-bkg
    return conf_lower,conf_upper

def poiss_conf_lim(mu,p_conf):
    '''
    Name:
        poiss_conf_lim

    Purpose:
        Compute confidence limits on a measured/known background for given quantiles
        assuming the background is the mean of a Poisson distribution.

    Arguments:
        :mu (*float*): known/measured counts
        :p_conf (*float* or *ndarray*): quantile(s) of the Poisson CDF

    Returns:
        :conf (*ndarray*): counts at the requested quantiles
    '''
    p_conf = atleast_1d(asarray(p_conf,dtype=float))
    # Poisson CDF over a range wide enough to reach ~1 (also for mu ~ 0)
    k = arange(0,mu+10*sqrt(mu)+10,1)
    cdf = gammaincc(k+1,mu)
    # confidences from quantiles
    return interp(p_conf,cdf,k)

def skellam_conf_lim(mu1,mu2,p_conf):
    '''
    Name:
        skellam_conf_lim

    Purpose:
        Compute confidence limits on a measured/known difference of Poisson variates
        for given quantiles.

    Arguments:
        :mu1 (*float*): known/measured counts 1 (gross signal)
        :mu2 (*float*): known/measured counts 2 (background)
        :p_conf (*float* or *ndarray*): quantile(s) of the Skellam CDF

    Returns:
        :conf (*ndarray*): count differences at the requested quantiles
    '''
    p_conf = atleast_1d(asarray(p_conf,dtype=float))
    # degenerate cases: a single Poisson variate
    if mu2 <= 0:
        return poiss_conf_lim(mu1,p_conf)
    if mu1 <= 0:
        return -poiss_conf_lim(mu2,1-p_conf)
    # Skellam CDF over both tails (the difference can be negative)
    n = arange(floor(-(mu2+10*sqrt(mu2)+10)),mu1+10*sqrt(mu1)+10,1)
    cdf = cumsum(skellam_pmf(n,mu1,mu2))
    # confidences from quantiles
    return interp(p_conf,cdf,n)

def calc_det_prob(sig,bkg):
    '''
    Name:
        calc_det_prob

    Purpose:
        Calculate the probability that measured counts were sampled from the
        distribution of background counts.

    Arguments:
        :sig (*float*): gross signal counts
        :bkg (*float*): background counts

    Returns:
        :p_nb (*float*): probability P(>=N|B) that the background alone
                            produces at least the measured counts
        :signif (*float*): normal significance corresponding to P(>=N|B)
                             assuming a normal distribution

    Non-integer counts are floored for a conservative estimate.
    '''
    # conservative: integer counts only
    sig = sig//1
    # zero counts are never a detection
    if sig <= 0:
        return 1.,0.
    # P(>=N|B) = 1 - CDF(N-1) = 1 - Q(N,B) = P(N,B), computed directly as the
    # regularized lower incomplete Gamma function to avoid round-off in 1-CDF
    p_nb = float(gammainc(sig,bkg))
    # significance is probit(1-p) = -probit(p); inf if p underflows to 0
    signif = float(-ndtri(p_nb))
    if signif < 0:
        signif = 0.
    return p_nb,signif

def poisson_pmf(n,mu):
    '''
    Name:
        poisson_pmf

    Purpose:
        Compute the Poisson probability of getting counts n given some mean mu.

    Arguments:
        :n (*float*): number of counts
        :mu (*float*): mean counts of distribution

    Returns:
        :pmf (*float*): Poisson probability mass function at n
    '''
    # compute the Poisson probability, recalling x!=gamma(x+1)
    return exp( xlogy(n,mu) - (mu + gammaln(n+1)) )

def skellam_pmf(n,mu1,mu2):
    '''
    Name:
        skellam_pmf

    Purpose:
        Compute the Skellam probability of getting some difference n between counts
        given means mu1 and mu2 for two Poisson distributions.

    Arguments:
        :n (*float* or *ndarray*): difference in counts
        :mu1 (*float*): mean counts of distribution 1
        :mu2 (*float*): mean counts of distribution 2

    Returns:
        :pmf (*float*): Skellam probability mass function n ~ mu1 - mu2
    '''
    n = asarray(n,dtype=float)
    # exp(-(mu1+mu2)) I_n(x) = exp(-(sqrt(mu1)-sqrt(mu2))^2) ive_n(x),
    # evaluated in log space so large mu or |n| neither overflow nor give nan
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',RuntimeWarning)
        lnp = -(sqrt(mu1)-sqrt(mu2))**2 + 0.5*n*log(mu1/mu2) \
              + log(ive(abs(n),2*sqrt(mu1*mu2)))
    return exp(lnp)

def skellam_cdf(n,mu1,mu2):
    '''
    Name:
        skellam_cdf

    Purpose:
        Cumulative Skellam probability P(K <= n) for K = N1 - N2.
    '''
    kmin = floor(-(mu2+10*sqrt(mu2)+10))
    k = arange(kmin,floor(n)+1,1)
    return float(skellam_pmf(k,mu1,mu2).sum())

def sample_source(gross,bkg,p_conf,n_samp=int(100000),p_det=0.1587):
    '''
    Name:
        sample_source

    Purpose:
        Sample variates from the likelihood distribution of a measured signal given
        the gross signal and the background. Determines confidence intervals of
        the source signal given the gross signal, background, and a range of
        probabilities for the desired confidence ratios. Builds log likelihood
        distribution from the confidence intervals and probabilities and samples
        this likelihood distribution a given number of times.

    Arguments:
        :gross (*float*): gross signal
        :bkg (*float*): background noise in signal
        :p_conf (*float* or *ndarray*): probability intervals of the desired
                                confidence intervals

    Keyword Arguments:
        :n_samp (*int*): number of samples to draw from the likelihood distribution
        :p_det (*float*): threshold probability for detection. Default is 0.1587.

    Returns:
        :samples (*ndarray*): 1xn_samp array of samples of the likelihood
                                distribution for source = gross - background
    '''
    # conservative: integer counts only
    gross = gross//1
    p_conf = atleast_1d(asarray(p_conf,dtype=float))
    # if source is strongly detected: difference of Poisson (Skellam) variates
    if gross-bkg > 256:
        gross_samp = poisson(gross,n_samp).astype('float64')
        bkg_samp = poisson(bkg,n_samp).astype('float64')
        samples = gross_samp - bkg_samp
    # if source is detected, sample the Feldman & Cousins intervals
    elif calc_det_prob(gross,bkg)[0] < p_det :
        # quantiles corresponding to probability intervals
        quants = concatenate([0.5-0.5*p_conf[::-1],[0.5],0.5+0.5*p_conf])
        # log likelihoods at the corresponding normal deviates
        ll = -0.5*ndtri(quants)**2
        # Feldman & Cousins confidence intervals
        conf_lower,conf_upper = feldman_cousins(gross,bkg,p_conf)
        # merge confidence intervals
        conf = concatenate([conf_lower[::-1],[gross-bkg],conf_upper])
        ## clip out extra zeros and bad upper limits (max machine precision)
        i_min = 0
        low = where(conf<=0.01)[0]
        if len(low)>0:
            i_min = int(low[-1])
        clip = [i for i in range(i_min,len(conf)) if conf[i] < 2**50]
        conf,ll = conf[clip],ll[clip]
        # sample deviates from likelihood distribution using inverse transform
        samples = invtrans_interp(conf,ll,n_samp=n_samp)
    # otherwise, sample background
    else:
        samples = poisson(bkg,n_samp).astype('float64')-bkg
    return samples

def cumtrapz(x,y,norm=True):
    '''
    Name:
        cumtrapz

    Purpose:
        Compute the cumulative integral of a given integrand using trapezoid rule.
        Optionally normalizes so that the integral goes to 1 over the range of x.

    Arguments:
        :x (*ndarray*): integrand abscissa
        :y (*ndarray*): integrand ordinate

    Keyword Arguments:
        :norm (*bool*): Optional normalization so that total integral over x is 1.

    Returns:
        :cumint (*ndarray*): cumulative integral at each value of x
    '''
    x = asarray(x,dtype=float)
    y = asarray(y,dtype=float)
    # trapezoid integral for non-uniform spacing in x
    cumint = concatenate([[0.],cumsum(0.5*(y[:-1]+y[1:])*diff(x))])
    # normalize
    if norm:
        cumint/=cumint[-1]
    return cumint

def invtrans_interp(x,ll,n_samp=int(100000)):
    '''
    Name:
        inv_trans_interp

    Purpose:
        Use inverse transform method to sample deviates from a log likelihood
        function given only a set of nodes defining the log likelihood. CDF is
        calculated using trapezoid rule. Variable x is interpolated with respect to
        the CDF to translate uniform deviates into the desired distribution.

    Arguments:
        :x (*ndarray*): nodes of variable x at which the log likelihood is known
        :ll (*ndarray*): log likelihood nodes of values x

    Keyword Arguments:
        :n_samp (*int*): number of deviates to sample from the interpolated log
                                likelihood distribution

    Returns:
        :samples (*ndarray*): samples of log likelihood
    '''
    # use cumulative trapezoid rule to calculate CDF
    cdf = cumtrapz(x,exp(ll),norm=True)
    # sample some uniform variates
    uvar = rand(n_samp)
    # interpolate to get deviates
    return interp(uvar,cdf,x)

def feldman_cousins(gross,bkg,p_conf,delta_mu=0.01,max_block=2**22):
    '''
     Name:
        feldman_cousins

    Purpose:
        Compute Neyman-Pearson confidence intervals following Feldman & Cousins
        1998, Phys.Rev.D.,57,3873, as originally implemented by Worseck et al 2016,
        ApJ 825, 144, and Makan et al 2020, in C.

    Arguments:
        :gross (*float*): measured gross counts (floored to an integer)
        :bkg (*float*): measured/model background counts
        :p_conf (*float*, *list*, or *np.ndarray*): probability confidence
                                interval(s) to evaluate mu

    Keyword Arguments:
        :delta_mu (*float*): resolution in the simulated measurements mu. Small
                                values will improve contraints but require much more
                                computation time. Lower limit of 1e-4 and upper
                                limit of sqrt(gross) are imposed for speed and
                                sufficient sampling. Default is delta_mu = 0.01
        :max_block (*int*): max number of array elements processed at once;
                                bounds memory use (~8 bytes x 6 arrays each).

    Returns:
        :conf_lower (*np.ndarray*): 1xN array of lower confidence intervals where
                                N is the number of provided confidence values
        :conf_upper (*np.ndarray*): 1xN array of upper confidence intervals where
                                N is the number of provided confidence values
    '''
    # conservative: integer counts only
    gross = gross//1
    # source is gross - background counts
    src = gross - bkg
    # pseudo error is Poissonian sqrt(gross) counts
    sq_gross = sqrt(gross)
    # check on delta_mu
    if delta_mu < 1e-4 or delta_mu > max(sq_gross,1.):
        warnings.warn(f"Provided delta_mu={delta_mu} is out of bounds. "
                      "Reverting to default delta_mu=0.01.")
        delta_mu = 0.01
    # check on p_conf data type
    p_conf = atleast_1d(asarray(p_conf,dtype=float))
    n_p = len(p_conf)
    # mu values to consider range over (gross-bkg) +/- 5*sqrt(gross)
    # for increments of delta_mu in mu, imposing mu > 0
    mu_init = max([src-5*sq_gross,0])//1.
    # fix round-off errors ("mu" in C script)
    mu = npround(arange(mu_init,src+5*sq_gross+delta_mu,delta_mu),6)
    # number of mu values ("n" in C script)
    n_mu = len(mu)
    # counts to consider for each mu ("m" in C script)
    n_counts = int(3*gross+101)
    # values of n ("must_test" in C script)
    n_vals = arange(0,n_counts,1.)
    # max(n-bkg,0) ("mubest" in C script)
    mu_b = maximum(n_vals-bkg,0.)
    # log n!, and log probability of test mu (mu_b) given n -- same for all mu
    lnfact = gammaln(n_vals+1)
    ln_test = xlogy(n_vals,mu_b+bkg)-(mu_b+bkg)-lnfact
    prob_test = exp(ln_test)
    # mu confidence values for each simulated source mu
    mu_min = zeros((n_mu,n_p))+2**52
    mu_max = zeros((n_mu,n_p))
    # process blocks of mu values at once to vectorize while bounding memory
    step = max(1,int(max_block//n_counts))
    for i0 in range(0,n_mu,step):
        lam = mu[i0:i0+step,None]+bkg
        rows = arange(lam.shape[0])
        # Poisson log likelihood to prevent float overflow
        ln_prob = xlogy(n_vals,lam)-lam-lnfact
        # probability for assumed mu given n counts
        prob = exp(ln_prob)
        # ratio of mu probabilities given n_vals to test probabilities;
        # fall back on log space wherever the test probability underflows
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',RuntimeWarning)
            ratio = where(prob_test>0,prob/prob_test,exp(ln_prob-ln_test))
        # sort indices from largest to smallest probability ratio
        inds = argsort(ratio,axis=1)[:,::-1]
        # cumulative sum of probabilities along sorted ratio
        cprob = cumsum(take_along_axis(prob,inds,axis=1),axis=1)
        # running max/min of n over the accepted set as it grows
        n_sorted = n_vals[inds]
        run_max = maximum.accumulate(n_sorted,axis=1)
        run_min = minimum.accumulate(n_sorted,axis=1)
        # get confidences for each prescribed confidence interval
        for j,p_max in enumerate(p_conf):
            # last index where sum probabilities ~ confidence interval probability
            l = minimum((cprob<p_max).sum(axis=1),n_counts-1)
            # max and min mu vals are max and min n vals within interval
            mu_max[i0:i0+step,j] = run_max[rows,l]
            mu_min[i0:i0+step,j] = run_min[rows,l]
    # confidence interval arrays ("errordown" and "errorup" in C code)
    conf_lower = zeros(n_p)
    conf_upper = zeros(n_p)+2**52
    # get confidences for each prescribed confidence interval
    for j in range(n_p):
        # check max mu values to get lower confidence intervals
        # where max mu corresponds to gross counts
        min_inds = where(abs(mu_max[:,j]-gross) < delta_mu)[0]
        if len(min_inds) > 0:
            conf_lower[j] = min(mu[min_inds])
        # check min mu values to get upper confidence intervals
        # where min mu corresponds to gross counts
        max_inds = where(abs(mu_min[:,j]-gross) < delta_mu)[0]
        if len(max_inds) > 0:
            conf_upper[j] = max(mu[max_inds])
    # return confidence intervals
    return conf_lower,conf_upper
