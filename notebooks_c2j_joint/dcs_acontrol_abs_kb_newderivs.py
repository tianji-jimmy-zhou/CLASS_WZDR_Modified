import numpy as np
from default_class_params_newderivs import common_settings,gdmdir
import sys
sys.path.insert(0, "../python/build/lib.macosx-10.9-x86_64-3.8/")


def fine_dcs2(NT,NK,NCx,NCy,coarse_grid,kvals,a_arr,epsilon,amin,amax,kmin,kmax):
    atry=1.e-12
    imin=0
    while(atry<=amin):
        atry=a_arr[imin+epsilon]
        imin+=1
      #  print(atry,amin)
    if(imin>0):
        imin-=1
 #   print('imin=',imin)
    imax=0
    while(atry<=amax):
        atry=a_arr[imax+epsilon]
        imax+=1
      #  print(atry,amin)
    if(imax>0):
        imax-=2
  #  print('imax=',imax)  

    jmin=0
    ktry=1.e-12
    while(ktry<=kmin):
        ktry=kvals[jmin+epsilon]
        jmin+=1
      #  print(jtry,kmin)
    if(jmin>1):
        jmin-=2
    #print('jmin=',jmin)
    jmax=0
    while(ktry<=kmax):
        ktry=kvals[jmax+epsilon]
        jmax+=1
      #  print(ktry,kmin)
    if(jmax>0):
        jmax-=1
 #   print('jmax=',jmax)
    
      
    
    
    
    width=(jmax-jmin)/NCy
    height=(imax-imin)/NCx
  
    k_lbounds=[]
    k_ubounds=[]
    for jj in range(NCy):
        k_lbounds.append(int(jj*width)+jmin)
        k_ubounds.append(int(jj*width+width)+jmin)
    if (jmax >(NT-1)):
        k_ubounds[NCy-1]=NK-1       
    a_lbounds=[]
    a_ubounds=[]
    for ii in range(NCx):
        a_lbounds.append(int(ii*height)+imin)
        a_ubounds.append(int(ii*height+imin+height))
    if (imax >(NT-1)):
        a_ubounds[NCx-1]=NT-1   
    q=np.zeros((NT,NK))
 #   print(k_ubounds)
 #   print(a_ubounds)
    av=a_arr[epsilon:NT+epsilon]
    kv=kvals[epsilon:NK+epsilon]
    for i in range(NCx):
        acen=np.log((a_arr[int(a_lbounds[i])]+a_arr[int(a_ubounds[i])])*0.5)
        dela= -(np.log(a_arr[int(a_lbounds[i]+epsilon)])-np.log(a_arr[int(a_ubounds[i]+epsilon)]))/4.710
        arga=0.5*np.power((np.array(np.log(av))-acen)/dela,2.0e0)

        for j in range(NCy):
            kcen=(np.log(kvals[int(k_lbounds[j])])+np.log(kvals[int(k_ubounds[j])]))*0.5
            delk= -(np.log(kvals[int(k_lbounds[j])+epsilon])-np.log(kvals[int(k_ubounds[j])+epsilon]))/4.710
            argk=0.5*np.power((np.log(np.array(kv))-kcen)/delk,2.0e0)
           # print(arga)
            #print(np.exp(-max(arg)),np.exp(-min(arg)),np.exp(-min(arga)),np.exp(-max(arga)))
            kfa,afa= np.meshgrid(argk,arga)
            if (coarse_grid[i,j]!=0.e0):
                q[a_lbounds[i]:a_ubounds[i],k_lbounds[j]:k_ubounds[j]]=coarse_grid[i,j]
                #/(dela*delk)
#                q=coarse_grid[i,j]*np.exp(-kfa)*np.exp(-afa)/np.sqrt(4*np.pi*np.power(dela,2.e0))

   # print(dela,delk)
    return q
            # print(width,height)



def pixel_coarse(NT,NK,NCx,NCy,kbin,tbin,epsilon,kvals,a_arr,amin,amax,kmin,kmax):
    atry=1.e-12
    imin=0
    while(atry<=amin):
        atry=a_arr[imin+epsilon]
        imin+=1
    if(imin>0):
        imin-=1
      #  print(atry,amin)
   # print('imin=',imin)
    
    imax=0
    while(atry<amax):
        atry=a_arr[imax+epsilon]
        imax+=1
      #  print(atry,amin)
    if(imax>0):
        imax-=2
 #   print('imax=',imax)
    
    ktry=1.e-12
    jmin=0
    while(ktry<=kmin):
        ktry=kvals[jmin+epsilon]
        jmin+=1
    if(jmin>0):
        jmin-=1
      #  print(atry,amin)
   # print('imin=',imin)
    
    jmax=0
    while(ktry<=kmax):
        ktry=kvals[jmax+epsilon]
        jmax+=1
      #  print(atry,amin)
    if(jmax>0):
        jmax-=2
    
    
    
    
    
    NKuse=NK-2*epsilon
    NTuse=NT-2*epsilon
    width=(jmax-jmin)/NCy
    height=(imax-imin)/NCx
    
    k_lbounds=[]
    k_ubounds=[]
    for ii in range(NCy):
        k_lbounds.append(int(ii*width)+jmin)
        k_ubounds.append(int(ii*width+width)+jmin)
    if (jmax >=(NKuse-1)):
  #      print('yap')
        k_ubounds[NCx-1]=NKuse-1 
    
    a_lbounds=[]
    a_ubounds=[]
    for jj in range(NCx):
        a_lbounds.append(int(jj*height)+imin)
        a_ubounds.append(int(jj*height+imin+height))
#        print(int(jj*height+imin+height))
    if (imax >=(NTuse-1)):
 #       print('yap')
        a_ubounds[NCx-1]=NTuse-1 
#    print('r',a_lbounds
#    print (k_lbounds[kbin],k_ubounds[kbin],a_lbounds[tbin],a_ubounds[tbin])
#    print(kbin*width+epsilon,kbin*width+epsilon+width,tbin*height+epsilon,tbin*height+epsilon+height)
 #   return [0,0,0,0]
    return float(kvals[k_lbounds[int(kbin)]+epsilon]),float(kvals[k_ubounds[int(kbin)]+epsilon]),float(a_arr[a_lbounds[int(tbin)]+epsilon]),float(a_arr[a_ubounds[int(tbin)]+epsilon])
#kl,kr,al,ar=pixel_coarse(749,1464,10,10,9,9,8,kvals,a_arr)
#print(kl,kr,al,ar)


def coarse_dcs2(NCx,NCy,ij_pairs,vals):
    array=np.zeros((NCx,NCy))
    for k in range(np.size(ij_pairs[:,0])):
        array[int(ij_pairs[k,0]),int(ij_pairs[k,1])]=vals[k]
    return array

   
def cs2_deriv(NT,NK,NCx,NCy,cs2_2d,x,y,ss,epsilon,tt_Cen,ee_Cen,te_Cen,pp_Cen,amin,amax,lnl,kvals,a_arr,kmin,kmax):
    import os
    import sys
    sys.path.insert(0, "../python/build/lib.linux-x86_64-3.6/")
    ij_pairs=np.zeros((1,2))
    ij_pairs[0,:]=np.array([int(x),int(y)]).astype(int)
    vals=np.zeros((1,1))
    kl,kr,al,ar=pixel_coarse(NT,NK,NCx,NCy,y,x,epsilon,kvals,a_arr,amin,amax,kmin,kmax)
    kcen=0.5*(kl+kr)
    akick=0.5*(al+ar)
 #   print('kl',kl,'kc',kcen,'kr',kr)
 #   print('al',al,'akick',akick,'ar',ar)
#    *horizon*horizon/(akick*kcen*kcen)
    vals[0,0]=ss
 #   print(ss)
    coarse_bump_shape=coarse_dcs2(int(NCx),int(NCy),ij_pairs,vals)
    fine_bump_shape=fine_dcs2(NT-2*epsilon,NK-2*epsilon,NCx,NCy,coarse_bump_shape,kvals,a_arr,epsilon,amin,amax,kmin,kmax)
    print('cs2shape',np.shape(cs2_2d))

    
    K,T= np.meshgrid(kvals,a_arr)

    cs2_2d_out=np.zeros((NT,NK))
    cs2_2d_out[epsilon:NT-epsilon,epsilon:NK-epsilon]=fine_bump_shape[:,:]
# 
    cs2_2d_out=cs2_2d_out+cs2_2d

#    cs2_2d_out+=cs2_2d


    from classy import Class
    from default_class_params_newderivs import common_settings,gdmdir
    
    np.savetxt(os.path.join(gdmdir,'cs2_out_'+str(int(x))+'_'+str(int(y))+'_amin_'+str(amin)+'_amax_'+str(amax)+'_kmin_'+str(kmin)+'_kmax_'+str(kmax)+'_p_svary.dat'), (cs2_2d_out).ravel())
        
 
    t0_cmb=2.725e0
    lmax=12000
  #  lmax=1000
    factor = 1.e12*(t0_cmb**2.e0)   

   
    horizon=common_settings['h']*100./2.99792e5

    common_settings['gdm_psd_filenames']=os.path.join(gdmdir,'w_T.dat')+','+os.path.join(gdmdir,'k_values.dat')+','+os.path.join(gdmdir,'cs2_out_'+str(int(x))+'_'+str(int(y))+'_amin_'+str(amin)+'_amax_'+str(amax)+'_kmin_'+str(kmin)+'_kmax_'+str(kmax)+'_p_svary.dat')+','+os.path.join(gdmdir,'sigma_T.dat')
#    common_settings['gdm_psd_filenames']=os.path.join(gdmdir,'w_T.dat')+','+os.path.join(gdmdir,'k_values.dat')+','+os.path.join(gdmdir,'cs2_T.dat')+','+os.path.join(gdmdir,'sigma_T.dat')

    #print(common_settings['gdm_psd_filenames'])

    Fwd = Class()
    Fwd.set(common_settings)
    Fwd.compute()
    
    if (lnl=='lens'):
        tt_fwd=Fwd.lensed_cl(lmax)['tt']
        ee_fwd=Fwd.lensed_cl(lmax)['ee']
        te_fwd=Fwd.lensed_cl(lmax)['te']
        pp_fwd=Fwd.lensed_cl(lmax)['pp']
        ell = Fwd.lensed_cl(lmax)['ell']

    else:
        tt_fwd=Fwd.raw_cl(lmax)['tt']
        ee_fwd=Fwd.raw_cl(lmax)['ee']
        te_fwd=Fwd.raw_cl(lmax)['te']
        pp_fwd=Fwd.raw_cl(lmax)['pp']
        ell = Fwd.raw_cl(lmax)['ell']
   
 
        
    #   double forward step 
#     
    cs2_2d_out[epsilon:NT-epsilon,epsilon:NK-epsilon]=2.0e0*fine_bump_shape[:,:]
    cs2_2d_out=cs2_2d_out+cs2_2d

#    # cs2_2d_out+=cs2_2d
#     cs2_2d_out=cs2_2d
# #   
# #   
    from classy import Class
    from default_class_params_newderivs import common_settings,gdmdir
    np.savetxt(os.path.join(gdmdir,'cs2_out_'+str(int(x))+'_'+str(int(y))+'_amin_'+str(amin)+'_amax_'+str(amax)+'_kmin_'+str(kmin)+'_kmax_'+str(kmax)+'_pp_svary.dat'), (cs2_2d_out).ravel())
# 
# 
#     
    common_settings['output']='tCl,pCl,lCl,mTk,mPk'
#     common_settings['gdm_psd_filenames']=os.path.join(gdmdir,'w_T.dat')+','+os.path.join(gdmdir,'k_values.dat')+','+os.path.join(gdmdir,'cs2_T.dat')+','+os.path.join(gdmdir,'sigma_T.dat')
# 
    common_settings['gdm_psd_filenames']=os.path.join(gdmdir,'w_T.dat')+','+os.path.join(gdmdir,'k_values.dat')+','+os.path.join(gdmdir,'cs2_out_'+str(int(x))+'_'+str(int(y))+'_amin_'+str(amin)+'_amax_'+str(amax)+'_kmin_'+str(kmin)+'_kmax_'+str(kmax)+'_pp_svary.dat')+','+os.path.join(gdmdir,'sigma_T.dat')
#    print(common_settings)
    tFwd = Class()
    tFwd.set(common_settings)
    tFwd.compute()
#     
    if (lnl=='lens'):
        tt_tfwd=tFwd.lensed_cl(lmax)['tt']
        ee_tfwd=tFwd.lensed_cl(lmax)['ee']
        te_tfwd=tFwd.lensed_cl(lmax)['te']
        pp_tfwd=tFwd.lensed_cl(lmax)['pp']
    else:
        tt_tfwd=tFwd.raw_cl(lmax)['tt']
        ee_tfwd=tFwd.raw_cl(lmax)['ee']
        te_tfwd=tFwd.raw_cl(lmax)['te']
        pp_tfwd=tFwd.raw_cl(lmax)['pp']


  #  =tt_fwd-tt_Cen

  #  tt_deriv=factor*(tt_fwd-tt_Cen)/ss
    tt_deriv=factor*(-3.e0*tt_Cen+4.e0*tt_fwd-tt_tfwd)/(2.0*ss)
#    ee_deriv=factor*(ee_fwd-ee_Cen)/ss
    ee_deriv=factor*(-3.e0*ee_Cen+4.e0*ee_fwd-ee_tfwd)/(2.0*ss)
 #   te_deriv=factor*(te_fwd-te_Cen)/ss
    te_deriv=factor*(-3.e0*te_Cen+4.e0*te_fwd-te_tfwd)/(2.0*ss)
 #   pp_deriv=factor*(pp_fwd-pp_Cen)/ss
    pp_deriv=factor*(-3.e0*pp_Cen+4.e0*pp_fwd-pp_tfwd)/(2.0*ss)

   
#
    #return [0,0,0,0]
    return ell,tt_deriv,ee_deriv,te_deriv,pp_deriv

def step(kmin,kmax,amin,amax,ktrial,atrial,ss,cs2_2d,nk,nt,aeq,horizon,background,epsilon,a_arr,kvals,NC):
    from scipy.interpolate import interp1d
    kl,kr,al,ar=pixel_coarse(nt,nk,NC,NC,ktrial,atrial,epsilon,kvals,a_arr,amin,amax,kmin,kmax)
    kc=(0.5*(kl+kr))
    ac=(0.5*(al+ar))
#    print(kc,ac)
    for v in range(nk):
      #  print(kvals[v],kc)
        if(kvals[v]<kc):
            if(kvals[v+1]>kc):
                ktarget=v
    for v in range(nt):
      #  print(kvals[v],kc)
        if(a_arr[v]<ac):
            if(a_arr[v+1]>ac):
                atarget=v
    cs2pix=cs2_2d[atarget,ktarget]
    bgH=interp1d(1./(1.+background['z']),(1./(1.+background['z']))*background['H [1/Mpc]'])
    kaH=kc/(bgH(ac))
    horizontanh=np.tanh(kaH)
    timetanh=np.tanh(ac/aeq)
    acoustictanh=np.tanh(1./(3.*np.abs(cs2pix))-1.)
    step=ss*timetanh*(1.e0-horizontanh)+ss*timetanh*horizontanh*1.e0/(1.e0+(ac*kc*kc/(horizon*horizon)))
    step=step+ss*(1.e0-timetanh)*(1.-acoustictanh)*(1.e0-horizontanh)
    step=step+ss*(1.e0-timetanh)*(1.-acoustictanh)*(horizontanh)*(1.e0/(1.e0+ac*ac*kc*kc/(horizon*horizon*1.e-4)))
    return step  
    
    
   
