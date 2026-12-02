#' @importFrom pracma interp1 cumtrapz histc disp zeros
#' @importFrom stats fft sd

ssvkernel = function(x,tin){
# [y,t,optw,gs,C,confb95,yb] = ssvkernel(x,t,W)
#
# Function `ssvkernel' returns an optimized kernel density estimate
# using a Gauss kernel function with bandwidths locally adapted to data.
#
# Examples:
# >> x = 0.5-0.5*log(rand(1,1e3)); t = linspace(0,3,500);
# >> [y,t,optw] = ssvkernel(x,t);
# This example produces a vector of kernel density estimates, y, at points
# specified in a vector t, using locally adaptive bandwidths, optw
# (a standard deviation of a normal density function).
#
# >> ssvkernel(x);
# By calling the function without output arguments, the estimated density
# is displayed.
#
# Input arguments:
# x:    Sample data vector.
# tin (optional):
#       Points at which estimation are computed.
# W (optional):
#       A vector of kernel bandwidths.
#       If W is provided, the optimal bandwidth is selected from the
#       elements of W.
#       * Do not search bandwidths smaller than a sampling resolution of data.
#       If W is not provided, the program searches the optimal bandwidth
#       using a golden section search method.
#
# Output arguments:
# y:    Estimated density
# t:    Points at which estimation was computed.
#       The same as tin if tin is provided.
#       (If the sampling resolution of tin is smaller than the sampling
#       resolution of the data, x, the estimation was done at smaller
#       number of points than t. The results, t and y, are obtained by
#       interpolating the low resolution sampling points.)
# optw: Optimal kernel bandwidth.
# gs:   Stiffness constants of the variable bandwidth examined.
#       The stifness constant is defined as a ratio of the optimal fixed
#       bandwidth to a length of a local interval in which a fixed-kernel
#       bandwidth optimization was performed.
# C:    Cost functions of stiffness constants.
# conf95:
#       Bootstrap confidence intervals.
# yb:   Booststrap samples.
#
#
# Usage:
# >> [y,t,optw] = ssvkernel(x);
# When t is not given in the input arguments, i.e., the output argument t
# is generated automatically.
#
# >> W = linspace(0.01,1,20);
# >> [y,t,optw] = ssvkernel(x,t,W);
# The optimal bandwidth is selected from the elements of W.
#
# >> [y,t,optw,confb95,yb] = ssvkernel(x);
# This additionally computes 95# bootstrap confidence intervals, confb95.
# The bootstrap samples are provided as yb.
#
#
# Optimization principle:
# The optimization is based on a principle of minimizing
# expected L2 loss function between the kernel estimate and an unknown
# underlying density function. An assumption is merely that samples
# are drawn from the density independently each other.
#
# The locally adaptive bandwidth is obtained by iteratively computing
# optimal fixed-size bandwidths wihtihn local intervals. The optimal
# bandwidths are selected such that they are selected in the intervals
# that are \gamma times larger than the optimal bandwidths themselves.
# The paramter \gamma was optimized by minimizing the L2 risk estimate.
#
# The method is described in
# Hideaki Shimazaki and Shigeru Shinomoto
# Kernel Bandwidth Optimization in Spike Rate Estimation
# Journal of Computational Neuroscience 2010
# http://dx.doi.org/10.1007/s10827-009-0180-4
#
#
# For more information, please visit
# http://2000.jukuin.keio.ac.jp/shimazaki/res/kernel.html
#
# See also SSKERNEL, SSHIST
#
# Bug fix
# 131004 fixed a problem for large values
#
# Hideaki Shimazaki
# http://2000.jukuin.keio.ac.jp/shimazaki


##################################################################
# Parameters Settings
M = 80;            #Number of bandwidths examined for optimization.

WinFunc = 'Boxcar'; #Window function ('Gauss','Laplace','Cauchy')

nbs = 1*1e2;        #number of bootstrap samples

x = matrix(x,1,length(x));

nargin <- length(as.list(match.call())) -1

if (nargin == 1){
  Range = max(x) - min(x);
  dt_samp = sort(diff(sort(x)))[1];
  tin = seq(min(x),max(x), length.out = min(ceiling(Range/dt_samp),1e3));
  t = tin;
  x_ab = x[as.logical((x >= min(tin)) *(x <= max(tin)))] ;
}else{
  Range = max(tin) - min(tin);
  x_ab = x[as.logical((x >= min(tin)) *(x <= max(tin)))] ;
  dt_samp = sort(diff(sort(x_ab)))[1];
  if (dt_samp > min(diff(tin))){
    t = seq(min(tin),max(tin), length.out =min(ceiling(Range/dt_samp),1e3));
  }else{
    t = tin;
  }
}

ddt = min(diff(t));

# Compute a globally optimal fixed bandwidth
#[yf,~,optWg] = sskernel(x,t);

# Create a finest histogram
y_hist = (histc(x_ab,t-ddt/2)$cnt)/ddt;
L = length(y_hist);
N = sum(y_hist*ddt);

##################################################
# Computing local MISEs and optimal bandwidths
disp('computing local bandwidths...');

#logexp = @(x) log(1+exp(x));
#ilogexp = @(x) log(exp(x)-1);

#Window sizes
WIN = logexp(seq(ilogexp(max(5*ddt)),ilogexp(1*Range),length.out = M));
W = WIN;        #Bandwidths

c = zeros(M,L);
for (j in 1:M){
  w = W[j];
  yh = fftkernel(y_hist,w/ddt);
  #computing local cost function
  c[j,] = yh^2 - 2*yh*y_hist + 2/sqrt(2*pi)/w*y_hist;
}


optws = zeros(M,L);
for (i in 1:M){
  Win = WIN[i];

  C_local = zeros(M,L);
  for (j in 1:M){
    #computing local cost function
    #c = yh.^2 - 2*yh.*y_hist + 2/sqrt(2*pi)/w*y_hist;
    C_local[j,] = fftkernelWin(c[j,],Win/ddt,WinFunc); #Eq.15 for t= 1...L
  }
  n = apply(C_local,2,function(x) which.min(x)[1])

  optws[i,] = W[n];
}


###################################################################
# Golden section search of the stiffness parameter of variable bandwidths.
# Selecting a bandwidth w/W = g.

disp('adapting local bandwidths...');

# Initialization
tol = 10^-5;
a = 1e-12; b = 1;
#a = 1.1; b = 1.11;

phi = (sqrt(5) + 1)/2;  #golden ratio

c1 = (phi-1)*a + (2-phi)*b;
c2 = (2-phi)*a + (phi-1)*b;

f1 = CostFunction(y_hist,N,t,ddt,optws,WIN,WinFunc,c1);
f2 = CostFunction(y_hist,N,t,ddt,optws,WIN,WinFunc,c2);
f1= f1$Cg
f2= f2$Cg

k = 1;

while  (( abs(b-a) > tol*(abs(c1)+abs(c2)) ) && k < 30){
  if (f1 < f2){
    b = c2;
    c2 = c1;
    c1 = (phi - 1)*a + (2 - phi)*b;

    f2 = f1;
    f1 = CostFunction(y_hist,N,t,ddt,optws,WIN,WinFunc,c1);
    yv1 = f1$yv
    optwp1 = f1$optwp
    f1= f1$Cg

    #optg = c1;
    yopt = yv1 / sum(yv1*ddt);
    optw = optwp1;
  }else{
    a = c1;
    c1 = c2;
    c2 = (2 - phi)*a + (phi - 1)*b;

    f1 = f2;
    f2 = CostFunction(y_hist,N,t,ddt,optws,WIN,WinFunc,c2);
    yv2 = f2$yv
    optwp2 = f2$optwp
    f2= f2$Cg

    #optg = c2;
    yopt = yv2 / sum(yv2*ddt);
    optw = optwp2;
  }
  k = k + 1;
}
disp('optimization completed.')


##################################################################
# Return results
y = interp1(t,as.numeric(yopt),tin);
optw = interp1(t,as.numeric(optw),tin);
t = tin;

obj = NULL
obj$y = y
obj$t = t
obj$optw = optw

return(obj)
}

CostFunction = function(y_hist,N,t,ddt,optws,WIN,WinFunc,g){
#Selecting w/W = g bandwidth

L = length(y_hist);
optwv = matrix(0,1,L);
for (k in 1:L){
  gs = t(optws[,k])/WIN;

  if (g > max(gs)){
    optwv[k] = min(WIN);
  }else{
    if (g < min(gs)){
      optwv[k] = max(WIN);
    }else{
      idx = which(gs >= g);
      idx = idx[length(idx)]
      optwv[k] = g*WIN[idx];
      #optwv(k) = optws(idx,k);#exp
    }
  }
}

#Nadaraya-Watson kernel regression
optwp = zeros(1,L);
for (k in 1: L){
 Z = WinFunc_eval(t[k]-t,optwv/g,WinFunc)
optwp[k] = sum(optwv*Z)/sum(Z);
}

#optwp = optwv;
#Density estimation with the variable bandwidth

# Baloon estimator
#yv = zeros(1,L);
#for k = 1: L
#    yv(k) = sum( y_hist*dt.*Gauss(t(k)-t,optwp(k),PI) ) / N;
#end
#yv = yv / sum(yv*dt);

# Baloon estimator (speed optimized)
idx = which(y_hist != 0);
y_hist_nz = y_hist[idx];
t_nz = t[idx];

yv = zeros(1,L);
for (k in 1: L)
yv[k] = sum(y_hist_nz*ddt*Gauss(t[k]-t_nz,optwp[k]));

yv = yv *N/sum(yv*ddt); #rate

# Sample points estimator
#yv = zeros(1,L);
#for k = 1: L
#    yv(k) = sum( y_hist_nz*dt.*Gauss(t(k)-t_nz,optwp(idx)) ) / N;
#end

#yv = yv / sum(yv*dt);

# Kernel regression
#for k = 1: L
#	yv(k) = sum(y_hist.*Gauss(t(k)-t,optwp))...
#        /sum(Gauss(t(k)-t,optwp));
#end
#yv = yv *N/ sum(yv*dt);
#end

#yv = zeros(1,L);
#for k = 1: L
#    yv(k) = sum( y_hist.*Gauss(t(k),optwp).*Boxcar(t(k)-t,optwp/g) ) ...
#        / sum(Gauss(t(k),optwp).*Boxcar(t(k)-t,optwp/g));
#end

#Cost function of the estimated density
cg = yv^2 - 2*yv*y_hist + 2/sqrt(2*pi)/optwp*y_hist;
Cg = sum(cg*ddt);

obj = NULL
obj$Cg = Cg
obj$yv = yv
obj$optwp = optwp
return(obj)
}

fftkernel=function(x,w){
  L = length(x);
  Lmax = L+3*w; #take 3 sigma to avoid aliasing

  #n = 2^(nextpow2(Lmax));
  n = 2^(ceiling(log2(Lmax)));

  if (L>=n)
    xtemp = x[1:n]
  if (L<n)
    xtemp = c(x,rep(0,n-L))

  X = fft(xtemp);

  f = c(-(0:(n/2)),seq(n/2-1,1,-1))/n;

  # Gauss
  K = exp(-0.5*(w*2*pi*f)^2);

  # Laplace
  #K = 1 ./ ( 1+ (w*2*pi*f).^2/2 );

  y = fft(X*K, inverse = TRUE)/n;

  if (all(Im(z <- zapsmall(y))==0))#Droppom
    y = as.numeric(z)

  y = y[1:L];

  return(y)
}

fftkernelWin = function(x,w,WinFunc){
  L = length(x);
  Lmax = L+3*w; #take 3 sigma to avoid aliasing

  #n = 2^(nextpow2(Lmax));
  n = 2^(ceiling(log2(Lmax)));

  if (L>=n)
    xtemp = x[1:n]
  if (L<n)
    xtemp = c(x,rep(0,n-L))

  X = fft(xtemp);

  f = c(-(0:(n/2)),seq(n/2-1,1,-1))/n;

  t = 2*pi*f;

  #Gauss
  K = exp(-0.5*(w*2*pi*f)^2);

  if (WinFunc=='Boxcar'){
    # Boxcar
    a = sqrt(12)*w;
    #K = (exp(1i*2*pi*f*a/2) - exp(-1i*2*pi*f*a/2)) ./(1i*2*pi*f*a);
    K = 2*sin(a*t/2)/(a*t);
    K[1] = 1;
  }
  if (WinFunc=='Laplace')
    K = 1 / ( 1+ (w*2*pi*f)^2/2 );
  if (WinFunc=='Cauchy')
    K = exp(-w*abs(2*pi*f))

  y = fft(X*K, inverse = TRUE)/n;

  if (all(Im(z <- zapsmall(y))==0))#Droppom
    y = as.numeric(z)

  y = y[1:L];
  return(y)
}

Gauss = function(x,w){
  y = 1/sqrt(2*pi)/w*exp(-x^2/2/w^2);
  return(y)
}

Laplace = function(x,w){
y = 1/sqrt(2)/w*exp(-sqrt(2)/w*abs(x));
return(y)
}

Cauchy = function(x,w){
y = 1/(pi*w*(1+ (x/w)^2));
return(y)
}

Boxcar = function(x,w){
  a = sqrt(12)*w;
  y = 1/a;
  y[abs(x) > a/2] = 0; #speed optimization
  return(y)
}


logexp = function(x){
  y = x
  y[x<1e2] = log(1+exp(x[x<1e2]));
  return(y)
}

ilogexp = function(x){
  #ilogexp = @(x) log(exp(x)-1);
  y = x
  y[x<1e2] = log(exp(x[x<1e2])-1);
  return(y)
}



WinFunc_eval = function(x,w,WinFunc){
  if (WinFunc=='Gauss')
  y = Gauss(x,w)
  if (WinFunc=='Boxcar')
    y = Boxcar(x,w)
  if (WinFunc=='Laplace')
    y = Laplace(x,w)
  if (WinFunc=='Cauchy')
    y = Cauchy(x,w)
  return(y)
}



fit_ssvkernel = function(y,Npoints){
  # Fit KDE with adaptive bandwith
  nargin <- length(as.list(match.call())) -1
  if (nargin == 1)
  Npoints = 500
  a = sd(y);
  x_max = max(y);
  x_min = min(y);
  Space = (x_max-x_min)/(Npoints-1);
  x_middle = seq(x_min,x_max,Space);           # Guarantees 500 points between min and max
  x_low = seq((x_min-Space),(x_min-a),-Space); # guarantees equal spacing from x_min-a to x_min
  x_up = seq((x_max+Space),(x_max+a),Space); # guarantees equal spacing from x_max to x_max + a


  if (Space<a){
    x = c(x_low[length(x_low):1],x_middle,x_up);
  }else{
    x = c((x_min-Space),x_middle,(x_max+Space));
  }
  E_points = length(x);    #  Effective number of points
  obj = ssvkernel(y,x);
  fx = obj$y
  x = obj$t
  Fx = cumtrapz(x,fx);

  if (abs((1-Fx[length(Fx)]))<0.0001){
    Fx = Fx/Fx[length(Fx)];
  }else{
    stop('The tolerance level is violated')
  }
  obj = NULL
  obj$x = x
  obj$fx = fx
  obj$Fx = Fx
  return(obj)
}

cdfeval = function(x,ssvdist){
  xtemp = x
  x[x<min(ssvdist$x)]=min(ssvdist$x)
  x[x>max(ssvdist$x)]=max(ssvdist$x)
  u = interp1(ssvdist$x,as.numeric(ssvdist$Fx),x) #,method="cubic")
  u[xtemp>max(ssvdist$x)] = 1
  u[xtemp<min(ssvdist$x)] = 0

  return(u)
}




pdfeval = function(x,ssvdist){
  xtemp = x
  x[x<min(ssvdist$x)]=min(ssvdist$x)
  x[x>max(ssvdist$x)]=max(ssvdist$x)
  fx = interp1(ssvdist$x,as.numeric(ssvdist$fx),x)
  fx[xtemp<min(ssvdist$x)] = 0
  fx[xtemp>max(ssvdist$x)] = 0
  return(fx)
}

icdfeval = function(u,ssvdist){
  x = interp1(as.numeric(ssvdist$Fx),as.numeric(ssvdist$x),u)
  return(x)
}


fit_ssvkernel_transformed = function(y,Npoints,dtrafo=function(x){1/x},trafoinv=function(x){exp(x)}){
  # Fit KDE with adaptive bandwith
  nargin <- length(as.list(match.call())) -1
  if (is.null(Npoints) == 1){Npoints = 500}
  a = sd(y);
  x_max = max(y);
  x_min = min(y);
  Space = (x_max-x_min)/(Npoints-1);
  x_middle = seq(x_min,x_max,Space);           # Guarantees 500 points between min and max
  x_low = seq((x_min-Space),(x_min-a),-Space); # guarantees equal spacing from x_min-a to x_min
  x_up = seq((x_max+Space),(x_max+a),Space); # guarantees equal spacing from x_max to x_max + a
#  x_middle = seq(x_min,x_max,Space); 

  if (Space<a){
    x = c(x_low[length(x_low):1],x_middle,x_up);
  }else{
    x = c((x_min-Space),x_middle,(x_max+Space));
  }
  E_points = length(x);    #  Effective number of points
  obj = ssvkernel(y,x);
  fx = obj$y*dtrafo(trafoinv(obj$t))
  x = trafoinv(obj$t)
 # x = x[which(1==(min(y)<=x)*(x<=max(y)))]
 # fx = fx[which(1==(min(y)<=x)*(x<=max(y)))]
  Fx = cumtrapz(x,fx);

  if (abs((1-Fx[length(Fx)]))<0.0001){
    Fx = Fx/Fx[length(Fx)];
  }else{
    stop('The tolerance level is violated')
  }
  obj = NULL
  obj$x = x
  obj$fx = fx
  obj$Fx = Fx
  return(obj)
}