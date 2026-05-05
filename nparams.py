
def set_nparams(expt):
	if(expt=='planck'):
		th_fwhm=7.1
		nlev=50.
		f_sky=0.65
	if (expt == 's4'):
		th_fwhm=1.5
		nlev=1.
		f_sky=0.65
	return th_fwhm,nlev,f_sky
