import numpy as np


def fine_dcs2(NT,NK,NCx,NCy,coarse_grid,kvals,a_arr,epsilon):
    width=NK/NCy
    height=NT/NCx
  
    k_lbounds=[]
    k_ubounds=[]
    for jj in range(NCy):
        k_lbounds.append(int(jj*width))
        k_ubounds.append(int(jj*width+width))
    k_ubounds[NCy-1]=NK-1
    
    a_lbounds=[]
    a_ubounds=[]
    for ii in range(NCx):
        a_lbounds.append(int(ii*height))
        a_ubounds.append(int(ii*height+height))
    a_ubounds[NCx-1]=NT-1   
    q=np.zeros((NT,NK))
 #   print(k_ubounds)
 #   print(a_ubounds)
    av=a_arr[epsilon:NT+epsilon]
    kv=kvals[epsilon:NK+epsilon]
    for i in range(NCx):
        acen=np.log((a_arr[int(a_lbounds[i])+epsilon]+a_arr[int(a_ubounds[i])+epsilon])*0.5)
        dela= -(np.log(a_arr[int(a_lbounds[i])+epsilon])-np.log(a_arr[int(a_ubounds[i])+epsilon]))/4.710

        arga=0.5*np.power((np.array(np.log(av))-acen)/dela,2.0e0)
        for j in range(NCy):
            kcen=(np.log(kvals[int(k_lbounds[j])+epsilon])+np.log(kvals[int(k_ubounds[j])+epsilon]))*0.5
            delk= -(np.log(kvals[int(k_lbounds[j])+epsilon])-np.log(kvals[int(k_ubounds[j])+epsilon]))/4.710

            argk=0.5*np.power((np.log(np.array(kv))-kcen)/delk,2.0e0)
           # print(arga)
            #print(np.exp(-max(arg)),np.exp(-min(arg)),np.exp(-min(arga)),np.exp(-max(arga)))
 #           kfa,afa= np.meshgrid(argk,arga)
#            # print(np.shape(kfa))
#            # print(np.shape(afa))
            if (coarse_grid[i,j]!=0.e0):
                q[a_lbounds[i]:a_ubounds[i],k_lbounds[j]:k_ubounds[j]]=coarse_grid[i,j]/(dela)
#                 print('kl', kvals[int(k_lbounds[j])],'kr',kvals[int(k_ubounds[j])],'al',a_arr[int(a_lbounds[i])],'ar',a_arr[int(a_ubounds[i])])
    
    return q
            # print(width,height)


