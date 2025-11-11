function Interior_dirichlet


% test integral equation discretization for Laplace
% interior problem

%%% Set the geometry.
% flag_geom    = 'clover';
flag_geom = 'circle';

% location to evaluate the solution at
x_trg = [0;0];
% location of the point charge that makes the 
% boundary conditions
x_src = [10;10];

% Number of gaussian nodes
Ngau = 5;
%number of gaussian panels.
Npan = 8;

% Gaussian panels implementation
 [tt,ww] = make_panels(Npan,Ngau);

 % % % % for trapeziodal implementation
% % %  Ntot = Ngau;
% % %  tt = linspace(0,2*pi,Ntot+1);
% % %  tt = tt(1:end-1);
% % %  h = tt(2)-tt(1);
% % %  ww = h*ones(Ntot,1);

[C,ww] = make_geom(tt,ww,flag_geom);
A = LOCAL_construct_A_diag(C,ww);

g = make_bdry(C,x_src);

% solve for boundary charge density

sigma = A\g;
uex = make_refsoln(x_trg,x_src);

uapp = LOCAL_evalpot(x_trg,C,sigma,ww);

abs(uex-uapp)/abs(uex)

plot(C(1,:),C(4,:),'k-')
hold on 
plot(x_trg(1),x_trg(2),'rx')
plot(x_src(1),x_src(2),'go')



keyboard

return

function [tt,ww] = make_panels(Npan,Ngau)

%star
t_sta = 0;
t_end = 2*pi;

tt_pan = linspace(t_sta,t_end,Npan+1);

% nodes is parameter space
tt = zeros(Npan*Ngau,1);
ww = zeros(Npan*Ngau,1);

for j = 1:Npan
    [x,w]=lgwt(Ngau,tt_pan(j),tt_pan(j+1));
    tt((j-1)*Ngau+1:j*Ngau) = x(end:-1:1);
    ww((j-1)*Ngau+1:j*Ngau) = w(end:-1:1);
end


return


function [C,ww] = make_geom(t,ww,flag_geom)

% N = number of nodes
N = length(t);
C = zeros(6,N);

if(strcmp(flag_geom,'circle'))
    %added second derivatives to calcluate the middle diagonal
    C(1,:) = cos(t);
    C(2,:) = -sin(t);
    C(3,:) = -cos(t);
    C(4,:) = sin(t);
    C(5,:) = cos(t);
    C(6,:) = -sin(t);
    
elseif(strcmp(flag_geom,'clover'))
    
    C(1,:) = (cos(3*t) +2).*cos(t);
    C(2,:) = -(3*sin(3*t).*cos(t)+(cos(3*t)+2).*sin(t));
    C(4,:) = (cos(3*t)+2).*sin(t);
    C(5,:) = (-3*sin(3*t).*sin(t)+(cos(3*t)+2).*cos(t));
    
    
elseif(strcmp(flag_geom,'star'))
    % starfish
    tt = t;
    r             = 0.5;  % Parameter controlling the discretization.
    k             = 5;    % Parameter controlling the discretization.
    
    C(1,:)        =   1.5*cos(tt) + (r/2)*            cos((k+1)*tt) + (r/2)*            cos((k-1)*tt);
    C(2,:)        = - 1.5*sin(tt) - (r/2)*(k+1)*      sin((k+1)*tt) - (r/2)*(k-1)*      sin((k-1)*tt);
    C(3,:)        = - 1.5*cos(tt) - (r/2)*(k+1)*(k+1)*cos((k+1)*tt) - (r/2)*(k-1)*(k-1)*cos((k-1)*tt);
    C(4,:)        =       sin(tt) + (r/2)*            sin((k+1)*tt) - (r/2)*            sin((k-1)*tt);
    C(5,:)        =       cos(tt) + (r/2)*(k+1)*      cos((k+1)*tt) - (r/2)*(k-1)*      cos((k-1)*tt);
    C(6,:)        = -     sin(tt) - (r/2)*(k+1)*(k+1)*sin((k+1)*tt) + (r/2)*(k-1)*(k-1)*sin((k-1)*tt);
    
    % % % % % if(strcmp(flag_geom,'pacman'))
    % % % % %
    % % % % %   C(1,:)        = -     sign(-pi+2*pi*tt).*sin(1.5*(-pi+2*pi*tt)); % x-coordinate x(t)
    % % % % %   C(2,:)        = -  1.5*sign(-pi+2*pi*tt).*cos(1.5*(-pi+2*pi*tt))*2*pi; % x'(t)
    % % % % %   C(3,:)        =  2.25*sign(-pi+2*pi*tt).*sin(1.5*(-pi+2*pi*tt))*4*pi^2; % x''(t)
    % % % % %   C(4,:)        =     tan(3*pi/4)*sin(-pi+2*pi*tt); % y(t)
    % % % % %   C(5,:)        =     tan(3*pi/4)*cos(-pi+2*pi*tt)*2*pi; % y'(t)
    % % % % %   C(6,:)        = -   tan(3*pi/4)*sin(-pi+2*pi*tt)*4*pi^2; %y''(t)
    % % % % %
    % % % % % elseif(strcmp(flag_geom,'tear'))
    % % % % %
    % % % % %   C(1,:)        =      2*sign(-pi+2*pi*tt).*sin((-pi+2*pi*tt)/2);
    % % % % %   C(2,:)        =      2*pi*sign(-pi+2*pi*tt).*cos((-pi+2*pi*tt)/2);
    % % % % %   C(3,:)        =      (2*pi)^2*-(1/2)*sign(-pi+2*pi*tt).*sin((-pi+2*pi*tt)/2);
    % % % % %   C(4,:)        =     -tan(pi/4)*sin(-pi+2*pi*tt);
    % % % % %   C(5,:)        =     -2*pi*tan(pi/4)*cos(-pi+2*pi*tt);
    % % % % %   C(6,:)        =     (2*pi)^2*tan(pi/4)*sin(-pi+2*pi*tt);
    
    
    
else
    fprintf(1,'This option for the geometry is not implemented.\n');
    keyboard
    
end
ww = ww.'.*sqrt(C(2,:).*C(2,:) + C(5,:).*C(5,:));

return

function B = LOCAL_construct_A_diag(C,ww)

N = size(C,2);
dd1   = C(1,:)' * ones(1,N) - ones(N,1) * C(1,:);
dd2   = C(4,:)' * ones(1,N) - ones(N,1) * C(4,:);
nn1   = ones(N,1)*(C(5,:)./sqrt(C(2,:).*C(2,:) + C(5,:).*C(5,:)));
nn2   = ones(N,1)*(-C(2,:)./sqrt(C(2,:).*C(2,:) + C(5,:).*C(5,:)));
ddsq  = (dd1.*dd1 + dd2.*dd2) + eye(N);
B     = (1/(2*pi))*(nn1.*dd1 + nn2.*dd2)./ddsq;
d_vec = (-C(6,:).*C(2,:) + C(3,:).*C(5,:))./...
    ((4*pi)*(C(2,:).^2 + C(5,:).^2).^1.5); %rmk 12.2
B     = B + diag(d_vec);
B     = B.*(ones(N,1)*ww) - 0.5*eye(N);
return


function vv = LOCAL_evalpot(x_trg,C,sigma,ww)

n  = size(C,2);
m  = size(x_trg,2);

X_g1  = x_trg(1,:)'*ones(1,n);
X_g2  = x_trg(2,:)'*ones(1,n);
Y_g1  = ones(m,1)*C(1,:);
Y_g2  = ones(m,1)*C(4,:);
Y_dg1 = ones(m,1)*C(2,:);
Y_dg2 = ones(m,1)*C(5,:);
ww    = ones(m,1)*ww;

EVAL = LOCAL_eval_kernel(X_g1,Y_g1,X_g2,Y_g2,Y_dg1,Y_dg2);
EVAL = EVAL.*ww;
vv   = EVAL*sigma;

return

function A = LOCAL_eval_kernel(X_g1,Y_g1,X_g2,Y_g2,Y_dg1,Y_dg2)

nn1  = ( Y_dg2./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
nn2  = (-Y_dg1./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
ddsq = (Y_g1 - X_g1).^2 + (Y_g2 - X_g2).^2;
A    = -1/(2*pi)*(nn1.*(Y_g1 - X_g1) + nn2.*(Y_g2 - X_g2))./ddsq;


return


function uex = make_refsoln(x_trg,x_src)

N = size(x_trg,2);


dd1 = (x_src(1)-x_trg(1)).^2;
dd2 = (x_src(2)-x_trg(2)).^2;
uex = -1/(2*pi)*log(sqrt(dd1+dd2)).';

return



function g = make_bdry(C,x_src)

N = size(C,2);


dd1 = (x_src(1)-C(1,:)).^2;
dd2 = (x_src(2)-C(4,:)).^2;
g = -1/(2*pi)*log(sqrt(dd1+dd2)).';



return

function [x,w]=lgwt(N,a,b)

% lgwt.m
%
% This script is for computing definite integrals using Legendre-Gauss
% Quadrature. Computes the Legendre-Gauss nodes and weights  on an interval
% [a,b] with truncation order N
%
% Suppose you have a continuous function f(x) which is defined on [a,b]
% which you can evaluate at any x in [a,b]. Simply evaluate it at all of
% the values contained in the x vector to obtain a vector f. Then compute
% the definite integral using sum(f.*w);
%
% Written by Greg von Winckel - 02/25/2004
N=N-1;
N1=N+1; N2=N+2;

xu=linspace(-1,1,N1)';

% Initial guess
y=cos((2*(0:N)'+1)*pi/(2*N+2))+(0.27/N1)*sin(pi*xu*N/N2);

% Legendre-Gauss Vandermonde Matrix
L=zeros(N1,N2);

% Derivative of LGVM
Lp=zeros(N1,N2);

% Compute the zeros of the N+1 Legendre Polynomial
% using the recursion relation and the Newton-Raphson method

y0=2;

% Iterate until new points are uniformly within epsilon of old points
while max(abs(y-y0))>eps
    
    
    L(:,1)=1;
    Lp(:,1)=0;
    
    L(:,2)=y;
    Lp(:,2)=1;
    
    for k=2:N1
        L(:,k+1)=( (2*k-1)*y.*L(:,k)-(k-1)*L(:,k-1) )/k;
    end
    
    Lp=(N2)*( L(:,N1)-y.*L(:,N2) )./(1-y.^2);
    
    y0=y;
    y=y0-L(:,N2)./Lp;
    
end


% Linear map from[-1,1] to [a,b]
x=(a*(1-y)+b*(1+y))/2;

% Compute the weights
w=(b-a)./((1-y.^2).*Lp.^2)*(N2/N1)^2;
return



