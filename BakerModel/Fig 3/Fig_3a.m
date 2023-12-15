dp/dt= -gamma*p + (alpha1 + alpha2*p^2/(1+p^2))/(1+a^2)
da/dt= -a + alpha4*p^2/(alpha3^2 + p^2)


par alpha1=0.3
par alpha2=5
par alpha3=0.5
par alpha4=3.5
par gamma=1.25


init p=0.03, a=0.02

@ maxstor=100001, bound=400001, tol=1e-6, atol=1e-6, total=100
@ AutoXmin=0, AutoXmax=2, AutoYmin=0, AutoYmax=1
@ Ntst=150, Ds=0.002, Dsmin=0.0001, Dsmax=0.09, Nmax=2000, ParMax=2
done
