import numpy as np

def total_cum_S(n,earr):
    s=-0.5e0*np.sum(np.log(earr[0:n]))+float(n)*(1.+np.log(2*np.pi))*0.5e0
    return s
def mean_s_per_m(n,earr):
    m=total_cum_S(n,earr)/float(n)
    return m
def s_of_n(n,earr):
    return total_cum_S(n,earr)-total_cum_S(n-1,earr)
def wn_entropy_var(n,earr):
    en=np.sum(1./np.power(earr[0:n],2.0))/float(n)
    en=np.sqrt(en)
    return float(n)*(np.log(en)+(1.+np.log(2.*np.pi))/2.0)
def wn_entropy_weight(n,earr):
    en=np.sum(np.power(earr[0:n],2.0))/float(n)
    en=1./np.sqrt(en)
    return float(n)*(np.log(en)+(1.+np.log(2.*np.pi))/2.0)
def inject_entropy(n,earr):
    return s_of_n(n,earr)-mean_s_per_m(n,earr)
