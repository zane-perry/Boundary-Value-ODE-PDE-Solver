% Jan. 27, 2015
%
% % %  This code solves the interior Helmholtz problem 
% % %  with Dirichlet boundary conditions on a smooth contour.

% This program illustrates modified Gaussian quadrature for discretizing
% BIEs in two dimensions.
%
%
% There are four routines for evaluating the matrix:
%
% These functions evaluated entries "on-the-fly".
%    LOCAL_construct_A_diag
%    LOCAL_construct_A_offd
%
%
% Several different kernels are tested:
%   'ls'   Laplace single layer potential
%   'ds'   Laplace single + double layer potential 
%   'hs'   Helmholtz single layer potential
%   'hd'   Helmholtz double layer potential
%   'hu'   Helmholtz combined field [single + i*kh*double]
% 
% 




function main08()
% rng('default')
% rng(5)

 main_helmholtz_interior_dirichlet


return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function main_helmholtz_interior_dirichlet
%%%%%%%%%%%%%%%

%%% Set some parameters.
L = 1:7;
info = zeros(3,length(L));

xxsrc = [0.5;0.5];

nint = 1;
xxint = [0.5 + 0.1*(rand(1,nint)-0.5);0.5+0.1*(rand(1,nint)-0.5)];
 xxtrg = xxint;

for j = 1:length(L)
    
Npan = 2^L(j);
Ngau = 10;
kh   = 4;
params = [0,1,kh];

% % create source points on exterior of geometry

% ntrg = 20;
% ttext = 2*pi*rand(ntrg,1);
% xxext = 5*2*[cos(ttext');sin(ttext')];
%  xxsrc = xxext;
  nsrc = length(xxsrc);
  qqsrc  = 1;


%%% Set the geometry.
flag_geom = 'box';

% fprintf(1,'flag_pot  relerr       errmax       errmsq');
% fprintf(1,'                        int_qq                   sum(qqsrc)\n');

% Create contribution from double layer
  flag_pot = 'hd';
 [D,C,ww]  = LOCAL_construct_A_diag(Npan,Ngau,params,flag_geom,flag_pot);
%  Create contribution from single layer
  flag_pot = 'hs';
 [S,~,~]  = LOCAL_construct_A_diag(Npan,Ngau,params,flag_geom,flag_pot);

  plot(C(1,:),C(4,:),'k.',xxsrc(1,:),xxsrc(2,:),'r.',xxtrg(1,:),xxtrg(2,:),'b.')

  keyboard
ntot = length(C);
info(1,j) = ntot;
ima = sqrt(-1);
 A = (-1/2*eye(ntot)+D-ima*abs(kh)*S);
 
 
  %%% Compute the Dirichlet data and the solution.
  uu_dir = LOCAL_ref_field(C([1,4],:),xxsrc,qqsrc,params,ww);
%   uu_ref = LOCAL_ref_field(xxtrg,     xxsrc,qqsrc,params,ones(1,length(xxtrg)));
  %%% Solve a reference problem.
       qq = A\uu_dir;
       flag_pot = 'hd';
   uud         = LOCAL_evalpot(xxtrg,C,qq,params,ww,flag_pot);
       flag_pot = 'hs';
   uus         = LOCAL_evalpot(xxtrg,C,qq,params,ww,flag_pot);
    uscat = uud-ima*abs(kh)*uus;

    usrc = LOCAL_ref_field(xxtrg,xxsrc,qqsrc,params,ones(1,size(xxtrg,2)));
    
    uu = uscat+usrc;
    
    info(2,j) = uscat;
    info(3,j) = usrc;
    info(4,j) = uu;
 fprintf(1,'uscat =  %10.7e \n',  uscat)
 fprintf(1,'uscat =  %10.7e \n',  usrc)
 fprintf(1,'utot =  %10.7e \n',  uu)
 
%    info(2,j) = norm(uu-uu_ref);
%    info(3,j) = norm(uu-uu_ref)/norm(uu_ref);
end
keyboard


return



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function C = LOCAL_construct_cont(tt,flag_geom)

C             = zeros(6,length(tt));

if(strcmp(flag_geom,'pacman'))

  C(1,:)        = -     sign(-pi+2*pi*tt).*sin(1.5*(-pi+2*pi*tt));
  C(2,:)        = -  1.5*sign(-pi+2*pi*tt).*cos(1.5*(-pi+2*pi*tt))*2*pi;
  C(3,:)        =  2.25*sign(-pi+2*pi*tt).*sin(1.5*(-pi+2*pi*tt))*4*pi^2;
  C(4,:)        =     tan(3*pi/4)*sin(-pi+2*pi*tt);
  C(5,:)        =     tan(3*pi/4)*cos(-pi+2*pi*tt)*2*pi;
  C(6,:)        = -   tan(3*pi/4)*sin(-pi+2*pi*tt)*4*pi^2;

elseif(strcmp(flag_geom,'tear'))

  C(1,:)        =      2*sign(-pi+2*pi*tt).*sin((-pi+2*pi*tt)/2);
  C(2,:)        =      2*pi*sign(-pi+2*pi*tt).*cos((-pi+2*pi*tt)/2);
  C(3,:)        =      (2*pi)^2*-(1/2)*sign(-pi+2*pi*tt).*sin((-pi+2*pi*tt)/2);
  C(4,:)        =     -tan(pi/4)*sin(-pi+2*pi*tt);
  C(5,:)        =     -2*pi*tan(pi/4)*cos(-pi+2*pi*tt);
  C(6,:)        =     (2*pi)^2*tan(pi/4)*sin(-pi+2*pi*tt);
 
else
  fprintf(1,'This option for the geometry is not implemented.\n');
  keyboard

end

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% This function constructs a sparse matrix "A_corr" that holds all
% "corrected" matrix entries corresponding to near-diagonal entries.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [A_corr,C,ww,xxint,xxext,tt] = LOCAL_construct_A_corr(Npan,Nref,Ngau,nint,next,...
                                                            params,flag_geom,flag_pot)
      
t_sta = params(1);
t_end = params(2);
kh    = params(3);

if (mod(Npan,2) == 1)
  fprintf(1,'ERROR: Npan must be even.\n');
  keyboard
end

Npan_half = round(Npan/2);
% vec       = linspace(0,1,Npan+1);
% h         = vec(2);
% tt_panels = [vec(1:Npan_half),(vec(Npan_half+1)-h*1./2.^(1:1:Nref)),...
%              vec(Npan_half+1), (vec(Npan_half+1)+h*1./2.^(Nref:(-1):1)),...
%              vec(Npan_half+2:end)]; 
% [tt,ww]                   = LOCAL_get_gauss_nodes(tt_panels,Ngau);
%          
% C1  = LOCAL_construct_cont(tt,flag_geom);
% 
%          keyboard
% tt_pan1 = -2.^(-(1:Nref));
% tt_pan2 = 2.^(-(Nref:(-1):1));
% mm_panels1 = 1/2*(tt_pan1);
% mm_panels2 = 1/2*(tt_pan2);
% 
%  tt_panels1 = [linspace(-pi,-1/2,Npan_half),mm_panels1];
%  tt_panels2 = [mm_panels2,linspace(1/2,pi,Npan_half)];
% % [tt1,ww_gauss1] = LOCAL_get_gauss_nodes(tt_panels1,Ngau);
% % [tt2,ww_gauss2] = LOCAL_get_gauss_nodes(tt_panels2,Ngau);
% % tt=[tt1,tt2];
% % ww = [ww_gauss1,ww_gauss2];
% 
% tt_panels= [ tt_panels1,0,tt_panels2];
if(strcmp(flag_geom,'tear')|| strcmp(flag_geom,'star'))
h             = 1/Npan;
% tt_panels     = [ linspace(-0.5,-h,Npan_half),...
%                  -h*(1./(2.^(1:Nref))),...
%                   0,...
%                   h*(1./(2.^(Nref:(-1):1))),...
%                   linspace( h, 0.5,Npan_half)];
tt_panels     = [-0.5,-0.5+h*(1./(2.^(Nref:(-1):1))),...
                  linspace(-0.5+h,-h,Npan_half),...
                 -h*(1./(2.^(1:Nref))),...
                  0,...
                  h*(1./(2.^(Nref:(-1):1))),...
                  linspace( h, 0.5-h,Npan_half),...
                  0.5-h*(1./(2.^(1:Nref))),0.5];

t_sta = -0.5;
t_end = 0.5;
elseif (strcmp(flag_geom,'circ') )
    tt_panels = linspace(-0.5,0.5,Npan);
    t_sta = -0.5;
    t_end = 0.5;
end

[tt,ww]                  = LOCAL_get_gauss_nodes(tt_panels,Ngau);
[tt_sing,ww_sing]         = LOCAL_get_gauss_singnodes(tt_panels,Ngau); % length:20*10*npanels
[tt_neighRht,ww_neighRht] = LOCAL_get_gauss_neighRht(tt_panels,tt,t_sta,t_end,Ngau); % length: 24*10*npanels
[tt_neighLft,ww_neighLft] = LOCAL_get_gauss_neighLft(tt_panels,tt,t_sta,t_end,Ngau);

C  = LOCAL_construct_cont2(tt,flag_geom);
ww = ww.*sqrt(C(2,:).^2 + C(5,:).^2);

C_sing      = LOCAL_construct_cont2(tt_sing,flag_geom);
ww_sing     = ww_sing.*sqrt(C_sing(2,:).^2 + C_sing(5,:).^2);

C_neighRht  = LOCAL_construct_cont2(tt_neighRht,flag_geom);
ww_neighRht = ww_neighRht.*sqrt(C_neighRht(2,:).^2 + C_neighRht(5,:).^2);

C_neighLft  = LOCAL_construct_cont2(tt_neighLft,flag_geom);
ww_neighLft = ww_neighLft.*sqrt(C_neighLft(2,:).^2 + C_neighLft(5,:).^2);
if(strcmp(flag_geom,'pacman'))
xxint = [0.5 + 0.1*(rand(1,nint)-0.5);0.1*(rand(1,nint)-0.5)];
elseif(strcmp(flag_geom,'tear'))
xxint = [1 + 0.5*(rand(1,nint)-0.5);0.5*(rand(1,nint)-0.5)];
elseif(strcmp(flag_geom,'circ')||strcmp(flag_geom,'star'))
xxint = [ 0.1*(rand(1,nint)-0.5);0.1*(rand(1,nint)-0.5)];
end
rmax  = sqrt(max(C(1,:).^2 + C(4,:).^2));
ttext = 2*pi*rand(1,next);
xxext = 1.6*[rmax*cos(ttext);rmax*sin(ttext)];
  
npanels = length(tt_panels)-1; % how many total panels

ker = cell(npanels, npanels);
A   = zeros(npanels*Ngau, npanels*Ngau);
if (Ngau == 10) 
    nlege = 20;
    nnear = 24;
elseif (Ngau == 16)
    nlege = 16;
    nnear = 48;
end
nn = nlege*Ngau;
for row=1:npanels

% correct the diagonal panels    
    ind_row = (row-1)*Ngau+1:row*Ngau;
    s = tt(ind_row); % row vector
    col = row;
    ind_sing = (col-1)*nn+1:col*nn;

    s_g1 = C(1,ind_row)'*ones(1,nlege);
    s_g2 = C(4,ind_row)'*ones(1,nlege);
    s_dg1 = C(2,ind_row)'*ones(1,nlege);
    s_dg2 = C(5,ind_row)'*ones(1,nlege);
    ws   = ww(ind_row)'*ones(1,nlege);
    wt   = ones(nlege,1)*ww(ind_row);
    
    t_g1   = reshape(C_sing(1,ind_sing)',nlege,Ngau)'; 
    t_g2   = reshape(C_sing(4,ind_sing)',nlege,Ngau)';
    t_dg1  = reshape(C_sing(2,ind_sing)',nlege,Ngau)'; 
    t_dg2  = reshape(C_sing(5,ind_sing)',nlege,Ngau)';
    t_sing = reshape(tt_sing(ind_sing)',nlege,Ngau)';
    w_sing = reshape(ww_sing(ind_sing)',nlege,Ngau)'; 
         
    % kernel interaction between coarse grid and fine grid
    ker{row,col} = LOCAL_eval_kernel(s_g1,t_g1,s_g2,t_g2,t_dg1,t_dg2,s_dg1,s_dg2,kh,flag_pot);
    ker{row,col} = ker{row,col}.*sqrt(ws).*sqrt(w_sing);
    % legendre interpolation from fine grid to coarse grid.
    singInterpMat = LOCAL_legendre_interp(s, t_sing, w_sing,Ngau); % cell(Ngau, 1)
    % sweep over each gauss node on the coarse grid and fill the ii
    % row of the box.  
    for ii=1:Ngau
      A((row-1)*Ngau+ii,(col-1)*Ngau+1:col*Ngau) = ker{row, col}(ii, :)*(singInterpMat{ii}./sqrt(wt));
    end
    
% correct the right panels    
    if (row == npanels), col = 1;
    else col = row + 1; end   
    
    ind_col  = (col-1)*Ngau+1:col*Ngau;
    t = tt(ind_col);    
    ind_sing = (row-1)*Ngau*nnear+1:row*Ngau*nnear;
    
    s_g1 = C(1,ind_row)'*ones(1,nnear);
    s_g2 = C(4,ind_row)'*ones(1,nnear);
    s_dg1 = C(2,ind_row)'*ones(1,nnear);
    s_dg2 = C(5,ind_row)'*ones(1,nnear);
    ws   = ww(ind_row)'*ones(1,nnear);
    wt   = ones(nnear,1)*ww(ind_col);
    
    t_g1   = reshape(C_neighRht(1,ind_sing)',nnear,Ngau)'; 
    t_g2   = reshape(C_neighRht(4,ind_sing)',nnear,Ngau)';
    t_dg1  = reshape(C_neighRht(2,ind_sing)',nnear,Ngau)'; 
    t_dg2  = reshape(C_neighRht(5,ind_sing)',nnear,Ngau)';
    t_neighRht = reshape(tt_neighRht(ind_sing)',nnear,Ngau)';
    w_neighRht = reshape(ww_neighRht(ind_sing)',nnear,Ngau)'; 
         
    ker{row,col} = LOCAL_eval_kernel(s_g1,t_g1,s_g2,t_g2,t_dg1,t_dg2,s_dg1,s_dg2,kh,flag_pot);
    ker{row,col} = ker{row,col}.*sqrt(ws).*sqrt(w_neighRht);
    neighInterpMat = LOCAL_legendre_interp(t, t_neighRht, w_neighRht,Ngau); 
    for ii=1:Ngau
      A((row-1)*Ngau+ii,(col-1)*Ngau+1:col*Ngau) = ker{row, col}(ii, :)*(neighInterpMat{ii}./sqrt(wt));
    end

% correct the left panels    
    if (row == 1), col = npanels;
    else col = row - 1; end
    
    ind_sing = (row-1)*Ngau*nnear+1:row*Ngau*nnear;
    ind_col  = (col-1)*Ngau+1:col*Ngau;
    t = tt(ind_col);

    s_g1 = C(1,ind_row)'*ones(1,nnear);
    s_g2 = C(4,ind_row)'*ones(1,nnear);
    s_dg1 = C(2,ind_row)'*ones(1,nnear);
    s_dg2 = C(5,ind_row)'*ones(1,nnear);
    ws   = ww(ind_row)'*ones(1,nnear);
    wt   = ones(nnear,1)*ww(ind_col);
    
    t_g1   = reshape(C_neighLft(1,ind_sing)',nnear,Ngau)'; 
    t_g2   = reshape(C_neighLft(4,ind_sing)',nnear,Ngau)';
    t_dg1  = reshape(C_neighLft(2,ind_sing)',nnear,Ngau)'; 
    t_dg2  = reshape(C_neighLft(5,ind_sing)',nnear,Ngau)';
    t_neighLft = reshape(tt_neighLft(ind_sing)',nnear,Ngau)';
    w_neighLft = reshape(ww_neighLft(ind_sing)',nnear,Ngau)'; 
         
    ker{row,col} = LOCAL_eval_kernel(s_g1,t_g1,s_g2,t_g2,t_dg1,t_dg2,s_dg1,s_dg2,kh,flag_pot);
    ker{row,col} = ker{row,col}.*sqrt(ws).*sqrt(w_neighLft);
    neighInterpMat = LOCAL_legendre_interp(t, t_neighLft, w_neighLft,Ngau); 
    for ii=1:Ngau
      A((row-1)*Ngau+ii,(col-1)*Ngau+1:col*Ngau) = ker{row, col}(ii, :)*(neighInterpMat{ii}./sqrt(wt));
    end
    
end
if((strcmp(flag_pot,'ds')) || (strcmp(flag_pot,'hd')) || (strcmp(flag_pot,'hu')))
  A = 0.5*speye(size(A)) + A; 
elseif((strcmp(flag_pot,'hp')))
  A = -0.5*speye(size(A)) + A; 
end 
A_corr = sparse(A);

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [A,C,ww] = LOCAL_construct_A_diag(Npan,Ngau,...
                                                       params,flag_geom,flag_pot)
      
% t_sta = params(1);
% t_end = params(2);
kh    = params(3);

if (strcmp(flag_geom,'circ')||strcmp(flag_geom,'star'))
    tt_panels = linspace(-0.5,0.5,Npan);
    t_sta = -0.5;
    t_end = 0.5;
elseif (strcmp(flag_geom,'box'))
 tmp_pan = linspace(0,1,Npan);
%  h  = tmp_pan(2)-tmp_pan(1);
%  tmp_pan = [0,h*(1./(2.^(Nref:(-1):1))),tmp_pan(2:end-1),...
%      tmp_pan(end)-h*(1./(2.^(1:Nref))),tmp_pan(end)];
 tt_panels =[0];
 for j= 1:4
     tt_panels = [tt_panels,j-1+tmp_pan(2:end)];
 end
    t_sta = 0;
    t_end = tt_panels(end);

end
         
         
[tt,ww]                   = LOCAL_get_gauss_nodes(tt_panels,Ngau);
[tt_sing,ww_sing]         = LOCAL_get_gauss_singnodes(tt_panels,Ngau); % length:20*10*npanels
[tt_neighRht,ww_neighRht] = LOCAL_get_gauss_neighRht(tt_panels,tt,t_sta,t_end,Ngau); % length: 24*10*npanels
[tt_neighLft,ww_neighLft] = LOCAL_get_gauss_neighLft(tt_panels,tt,t_sta,t_end,Ngau);
C  = LOCAL_construct_cont2(tt,flag_geom);
ww = ww.*sqrt(C(2,:).^2 + C(5,:).^2);
    
C_sing      = LOCAL_construct_cont2(tt_sing,flag_geom);
ww_sing     = ww_sing.*sqrt(C_sing(2,:).^2 + C_sing(5,:).^2);

C_neighRht  = LOCAL_construct_cont2(tt_neighRht,flag_geom);
ww_neighRht = ww_neighRht.*sqrt(C_neighRht(2,:).^2 + C_neighRht(5,:).^2);

C_neighLft  = LOCAL_construct_cont2(tt_neighLft,flag_geom);
ww_neighLft = ww_neighLft.*sqrt(C_neighLft(2,:).^2 + C_neighLft(5,:).^2);
  
  
npanels = length(tt_panels)-1; % how many total panels

[Y_g1,   X_g1   ] = meshgrid(C(1,:), C(1,:));
[Y_g2,   X_g2   ] = meshgrid(C(4,:), C(4,:));
[Y_dg1,  X_dg1      ] = meshgrid(C(2,:), C(2,:));
[Y_dg2,  X_dg2      ] = meshgrid(C(5,:), C(5,:));
[W_Y,    W_X    ] = meshgrid(ww, ww);

A = LOCAL_eval_kernel(X_g1,Y_g1,X_g2,Y_g2,Y_dg1,Y_dg2,X_dg1,X_dg2,kh,flag_pot);
A = sqrt(W_X).*A.*sqrt(W_Y);

if (Ngau == 10) 
    nlege = 20;
    nnear = 24;
elseif (Ngau == 16)
    nlege = 16;
    nnear = 48;
end
nn = nlege*Ngau;

ker = cell(npanels, npanels);
for row=1:npanels

% correct the diagonal panels    
    ind_row = (row-1)*Ngau+1:row*Ngau;
    s = tt(ind_row); 
    col = row;
    ind_sing = (col-1)*nn+1:col*nn;

    s_g1 = C(1,ind_row)'*ones(1,nlege);
    s_g2 = C(4,ind_row)'*ones(1,nlege);
    s_dg1 = C(2,ind_row)'*ones(1,nlege);
    s_dg2 = C(5,ind_row)'*ones(1,nlege);
    ws   = ww(ind_row)'*ones(1,nlege);
    wt   = ones(nlege,1)*ww(ind_row);
    
    t_g1   = reshape(C_sing(1,ind_sing)',nlege,Ngau)'; 
    t_g2   = reshape(C_sing(4,ind_sing)',nlege,Ngau)';
    t_dg1  = reshape(C_sing(2,ind_sing)',nlege,Ngau)'; 
    t_dg2  = reshape(C_sing(5,ind_sing)',nlege,Ngau)';
    t_sing = reshape(tt_sing(ind_sing)',nlege,Ngau)';
    w_sing = reshape(ww_sing(ind_sing)',nlege,Ngau)'; 
         
    ker{row,col} = LOCAL_eval_kernel(s_g1,t_g1,s_g2,t_g2,t_dg1,t_dg2,s_dg1,s_dg2,kh,flag_pot);
    ker{row,col} = ker{row,col}.*sqrt(ws).*sqrt(w_sing);
    singInterpMat = LOCAL_legendre_interp(s, t_sing, w_sing,Ngau);     
    for ii=1:Ngau
      A((row-1)*Ngau+ii,(col-1)*Ngau+1:col*Ngau) = ker{row, col}(ii, :)*(singInterpMat{ii}./sqrt(wt));
    end
    
% correct the right panels    
    if (row == npanels), col = 1;
    else col = row + 1; end   
    
    ind_col  = (col-1)*Ngau+1:col*Ngau;
    t = tt(ind_col);
    ind_sing = (row-1)*Ngau*nnear+1:row*Ngau*nnear;
    
    s_g1 = C(1,ind_row)'*ones(1,nnear);
    s_g2 = C(4,ind_row)'*ones(1,nnear);
    s_dg1 = C(2,ind_row)'*ones(1,nnear);
    s_dg2 = C(5,ind_row)'*ones(1,nnear);
    ws   = ww(ind_row)'*ones(1,nnear);
    wt   = ones(nnear,1)*ww(ind_col);
    
    t_g1   = reshape(C_neighRht(1,ind_sing)',nnear,Ngau)'; 
    t_g2   = reshape(C_neighRht(4,ind_sing)',nnear,Ngau)';
    t_dg1  = reshape(C_neighRht(2,ind_sing)',nnear,Ngau)'; 
    t_dg2  = reshape(C_neighRht(5,ind_sing)',nnear,Ngau)';
    t_neighRht = reshape(tt_neighRht(ind_sing)',nnear,Ngau)';
    w_neighRht = reshape(ww_neighRht(ind_sing)',nnear,Ngau)'; 
         
    ker{row,col} = LOCAL_eval_kernel(s_g1,t_g1,s_g2,t_g2,t_dg1,t_dg2,s_dg1,s_dg2,kh,flag_pot);
    ker{row,col} = ker{row,col}.*sqrt(ws).*sqrt(w_neighRht);
    neighInterpMat = LOCAL_legendre_interp(t, t_neighRht, w_neighRht,Ngau); 
    for ii=1:Ngau
      A((row-1)*Ngau+ii,(col-1)*Ngau+1:col*Ngau) = ker{row, col}(ii, :)*(neighInterpMat{ii}./sqrt(wt));
    end

% correct the left panels    
    if (row == 1), col = npanels;
    else col = row - 1; end
    
    ind_sing = (row-1)*Ngau*nnear+1:row*Ngau*nnear;
    ind_col  = (col-1)*Ngau+1:col*Ngau;
    t = tt(ind_col);

    s_g1 = C(1,ind_row)'*ones(1,nnear);
    s_g2 = C(4,ind_row)'*ones(1,nnear);
    s_dg1 = C(2,ind_row)'*ones(1,nnear);
    s_dg2 = C(5,ind_row)'*ones(1,nnear);
    ws   = ww(ind_row)'*ones(1,nnear);
    wt   = ones(nnear,1)*ww(ind_col);
    
    t_g1   = reshape(C_neighLft(1,ind_sing)',nnear,Ngau)'; 
    t_g2   = reshape(C_neighLft(4,ind_sing)',nnear,Ngau)';
    t_dg1  = reshape(C_neighLft(2,ind_sing)',nnear,Ngau)'; 
    t_dg2  = reshape(C_neighLft(5,ind_sing)',nnear,Ngau)';
    t_neighLft = reshape(tt_neighLft(ind_sing)',nnear,Ngau)';
    w_neighLft = reshape(ww_neighLft(ind_sing)',nnear,Ngau)'; 

    ker{row,col} = LOCAL_eval_kernel(s_g1,t_g1,s_g2,t_g2,t_dg1,t_dg2,s_dg1,s_dg2,kh,flag_pot);
    ker{row,col} = ker{row,col}.*sqrt(ws).*sqrt(w_neighLft);
    neighInterpMat = LOCAL_legendre_interp(t, t_neighLft, w_neighLft,Ngau); 
    for ii=1:Ngau
      A((row-1)*Ngau+ii,(col-1)*Ngau+1:col*Ngau) = ker{row, col}(ii, :)*(neighInterpMat{ii}./sqrt(wt));
    end
    
end


return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function A12 = LOCAL_A_submat(C,ww,ind1,ind2,A_corr,flag_pot,params)

%%% Extract various parameters.
n1       = length(ind1);
n2       = length(ind2);
kh       = params(3);

%%% Create the index vectors.
II  = reshape(ind1,n1,1) * ones(1,n2);
JJ  = ones(n1,1) * reshape(ind2,1,n2);
ii  = II(:)';
jj  = JJ(:)';

%%% Find the index vectors marking the different types of entries.
aa      = reshape(full(A_corr(ind1,ind2)),1,n1*n2);
indnear = find(aa);      % Entries stored in A_corr
indreg  = LOCAL_index_complement(indnear,n1*n2);

%%% Compute some vectors used in almost all kernels.
speed = sqrt(C(2,jj(indreg)).*C(2,jj(indreg)) + ...
             C(5,jj(indreg)).*C(5,jj(indreg)));
nn1   =  C(5,jj(indreg))./speed;
nn2   = -C(2,jj(indreg))./speed;
dd1   = C(1,jj(indreg)) - C(1,ii(indreg));
dd2   = C(4,jj(indreg)) - C(4,ii(indreg));
ima   = sqrt(-1);

if(strcmp(flag_pot,'ls'))    
  aa(indreg) = -1/(4*pi)*log(dd1.*dd1 + dd2.*dd2);

elseif(strcmp(flag_pot,'ds'))   
  ddsq = dd1.*dd1 + dd2.*dd2;  
  aa(indreg) = -1/(2*pi)*(nn1.*dd1 + nn2.*dd2)./ddsq ...
        -1/(4*pi)*log(ddsq);

elseif(strcmp(flag_pot,'hs'))
  dd         = sqrt(dd1.*dd1 + dd2.*dd2);
  aa(indreg) = ima/4*besselh(0, kh*dd);

elseif(strcmp(flag_pot,'hd'))
  dd         = sqrt(dd1.*dd1 + dd2.*dd2);
  aa(indreg) = (nn1.*dd1 + nn2.*dd2).*(1./dd).*(-kh*besselh(1, kh*dd))*ima/4;
    
elseif(strcmp(flag_pot,'hu'))
  dd          = sqrt(dd1.*dd1 + dd2.*dd2);
  aa(indreg)  = (nn1.*dd1 + nn2.*dd2).*(1./dd).*(-kh*besselh(1, kh*dd))*ima/4 ...
                 - ima*kh*besselh(0, kh*dd);
end

aa(indreg)  = sqrt(ww(ii(indreg)).*ww(jj(indreg))).*aa(indreg);  
A12 = reshape(aa,n1,n2);

return

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Given an index vector ind1, find ind2 = (1:n) - ind1.
% (In other words, [ind1,ind2] forms a permutation of (1:n).
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

function ind2 = LOCAL_index_complement(ind1,n)

indtmp       = 1:n;
indtmp(ind1) = 2*n*ones(1,length(ind1));
indtmp       = sort(indtmp);
ind2         = indtmp(1:(n-length(ind1)));

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function A = LOCAL_eval_kernel(X_g1,Y_g1,X_g2,Y_g2,Y_dg1,Y_dg2,X_dg1,X_dg2,kh,flag_pot)

if(strcmp(flag_pot,'ls')) 
    
  A  = -1/(4*pi)*log((Y_g1 - X_g1).^2 + (Y_g2 - X_g2).^2);

elseif(strcmp(flag_pot,'ds'))    
  nn1  = ( Y_dg2./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  nn2  = (-Y_dg1./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  ddsq = (Y_g1 - X_g1).^2 + (Y_g2 - X_g2).^2;
  A    = -1/(2*pi)*(nn1.*(Y_g1 - X_g1) + nn2.*(Y_g2 - X_g2))./ddsq ...
        -1/(4*pi)*log(ddsq);

elseif(strcmp(flag_pot,'lt'))    
  
  nn1_d  = ( Y_dg2./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  nn2_d = (-Y_dg1./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  nn1_n  = ( X_dg2./sqrt(X_dg1.*X_dg1 + X_dg2.*X_dg2));
  nn2_n  = (-X_dg1./sqrt(X_dg1.*X_dg1 + X_dg2.*X_dg2));
%   dd = (Y_g1 - X_g1).^2 + (Y_g2 - X_g2).^2;
   dd1 = Y_g1-X_g1;  dd2 = Y_g2-X_g2;
dd  = (dd1.*dd1 + dd2.*dd2);

dx1= -nn1_d.*dd1.^2-2*nn2_d.*dd2.*dd1+nn1_d.*dd2.^2;
dx2 = -2*nn1_d.*dd2.*dd1-nn2_d.*dd2.^2+nn2_d.*dd1.^2;

A = 1/(2*pi)*(nn1_n.*dx1+nn2_n.*dx2)./(dd.^2);
    
    
elseif(strcmp(flag_pot,'hs'))
  ima = sqrt(-1);
  dd  = sqrt((Y_g1 - X_g1).^2 + (Y_g2 - X_g2).^2);
  A   = ima/4*besselh(0, kh*dd);
    
elseif(strcmp(flag_pot,'hd'))
  ima = sqrt(-1);
  nn1 = ( Y_dg2./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  nn2 = (-Y_dg1./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  dd  = sqrt((Y_g1 - X_g1).^2 + (Y_g2 - X_g2).^2);
  A   = (nn1.*(Y_g1 - X_g1) + nn2.*(Y_g2 - X_g2)).*(1./dd).*(-kh*besselh(1, kh*dd))*ima/4;
        
elseif(strcmp(flag_pot,'hu'))
  ima = sqrt(-1);
  nn1 = ( Y_dg2./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  nn2 = (-Y_dg1./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  dd  = sqrt((Y_g1 - X_g1).^2 + (Y_g2 - X_g2).^2);
  A   = (nn1.*(Y_g1 - X_g1) + nn2.*(Y_g2 - X_g2)).*(1./dd).*(-kh*besselh(1, kh*dd))*ima/4 - ...
       ima*kh*besselh(0, kh*dd);

elseif(strcmp(flag_pot,'hp'))
  ima = sqrt(-1);
  nn1 = ( X_dg2./sqrt(X_dg1.*X_dg1 + X_dg2.*X_dg2));
  nn2 = (-X_dg1./sqrt(X_dg1.*X_dg1 + X_dg2.*X_dg2));
  dd  = sqrt((Y_g1 - X_g1).^2 + (Y_g2 - X_g2).^2);
  A   = -(nn1.*(Y_g1 - X_g1) + nn2.*(Y_g2 - X_g2)).*(1./dd).*(-kh*besselh(1, kh*dd))*ima/4;

elseif(strcmp(flag_pot,'ht'))
    ima = sqrt(-1);
     y = Y_g1+ima*Y_g2;
     x = X_g1+ima*X_g2;
    nx = -ima*(X_dg1+ima*X_dg2);
     nx = nx./abs(nx);
    ny = -ima*(Y_dg1+ima*Y_dg2);
     ny = ny./abs(ny);
d = y-x; r = abs(d);
csrx = conj(nx).*d;                     % (code taken from above)
csry = conj(ny).*d;             % cos src normals
cc = real(csry).*real(csrx)./(r.*r);
cdor = real(csry.*csrx) ./ (r.*r.*r);   % cos(phi-th) / r
A = (ima*kh/4)*besselh(1,kh*r) .* (-cdor) + (ima*kh*kh/4)*cc.*besselh(0,kh*r);  

else
  fprintf(1,'This option for the layer potential is not implemented.\n');
  keyboard
end
 
return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function LL = LOCAL_legendre_interp(s, t, w,Ngau)

n = length(t(1,:));
LL = cell(Ngau,1);

for i = 1:Ngau
  temp = (t(i,:)'*ones(1,Ngau^2) - repmat(s, n, Ngau))...
      ./(repmat(reshape((s'*ones(1,Ngau))', 1, Ngau^2), n, 1) - repmat(s, n, Ngau)); 
  for j = 1:Ngau
    temp(:, (j-1)*Ngau+j) = ones(n,1);
    LL{i}(:,j) = prod(temp(:, (j-1)*Ngau+1:j*Ngau), 2);
  end
  ww = w(i,:)'*ones(1,Ngau);
  LL{i} = LL{i}.*sqrt(ww);
end

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
 function uu = LOCAL_ref_field(xxtrg,xxsrc,qq,params,wwtrg)

ima = sqrt(-1);
ntrg  = size(xxtrg,2);
nsrc  = size(xxsrc,2);
DD1   = (xxtrg(1,:)' * ones(1,nsrc)) - ones(ntrg,1)*xxsrc(1,:);
DD2   = (xxtrg(2,:)' * ones(1,nsrc)) - ones(ntrg,1)*xxsrc(2,:);
DD    = DD1.*DD1 + DD2.*DD2;
kh = params(3);

if (kh == 0) % Laplace problem
  uu = -1/(4*pi)*log(DD)*reshape(qq,numel(qq),1).*sqrt(wwtrg.');
else % Helmholtz problem.
   uu = ima/4*besselh(0,kh*sqrt(DD))*reshape(qq,numel(qq),1).*sqrt(wwtrg.');
%   uu = ima/4*besselh(0,kh*sqrt(DD))*reshape(qq,numel(qq),1);
end

return

function uu = LOCAL_ref_field_neu(C,xxsrc,qq,params,wwtrg)
% make the neumann boundary data
ima = sqrt(-1);
ntrg  = size(C,2);
nsrc  = size(xxsrc,2);
Y_dg1 = C(2,:)'*ones(1,nsrc); Y_dg2 = C(5,:)'*ones(1,nsrc);
Y_g1 =  C(1,:)'*ones(1,nsrc);   Y_g2 = C(4,:)'*ones(1,nsrc);
X_g1 = ones(ntrg,1)*xxsrc(1,:); X_g2 = ones(ntrg,1)*xxsrc(2,:);

  nn1 = ( Y_dg2./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  nn2 = (-Y_dg1./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  dd  = sqrt((Y_g1 - X_g1).^2 + (Y_g2 - X_g2).^2);
kh = params(3);

if (kh == 0) % Laplace problem
DD1   = (C(1,:)' * ones(1,nsrc)) - ones(ntrg,1)*xxsrc(1,:);
DD2   = (C(4,:)' * ones(1,nsrc)) - ones(ntrg,1)*xxsrc(2,:);
DD    = DD1.*DD1 + DD2.*DD2;
  uu = -1/(4*pi)*log(DD)*reshape(qq,numel(qq),1).*sqrt(wwtrg.');
else % Helmholtz problem.
  uu = ((nn1.*(Y_g1 - X_g1) + nn2.*(Y_g2 - X_g2)).*(1./dd).*...
      (-kh*besselh(1, kh*dd)))*ima/4*reshape(qq,numel(qq),1).*sqrt(wwtrg.');
%   ima/4*besselh(0,kh*sqrt(DD))*reshape(qq,numel(qq),1).*sqrt(wwtrg.');
end

return


function uu = LOCAL_ref_field_neu_nowei(C,xxsrc,qq,params,wwtrg)
% make the neumann boundary data
ima = sqrt(-1);
ntrg  = size(C,2);
nsrc  = size(xxsrc,2);
Y_dg2 = C(5,:)'*ones(1,nsrc); Y_dg1 = C(2,:)'*ones(1,nsrc);
Y_g1 =  C(1,:)'*ones(1,nsrc);   Y_g2 = C(4,:)'*ones(1,nsrc);
X_g1 = ones(ntrg,1)*xxsrc(1,:); X_g2 = ones(ntrg,1)*xxsrc(2,:);

  nn1 = ( Y_dg2./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  nn2 = (-Y_dg1./sqrt(Y_dg1.*Y_dg1 + Y_dg2.*Y_dg2));
  dd  = sqrt((Y_g1 - X_g1).^2 + (Y_g2 - X_g2).^2);
kh = params(3);

if (kh == 0) % Laplace problem
DD1   = (C(1,:)' * ones(1,nsrc)) - ones(ntrg,1)*xxsrc(1,:);
DD2   = (C(4,:)' * ones(1,nsrc)) - ones(ntrg,1)*xxsrc(2,:);
DD    = DD1.*DD1 + DD2.*DD2;
  uu = -1/(4*pi)*log(DD)*reshape(qq,numel(qq),1).*sqrt(wwtrg.');
else % Helmholtz problem.
  uu = ((nn1.*(Y_g1 - X_g1) + nn2.*(Y_g2 - X_g2)).*(1./dd).*...
      (-kh*besselh(1, kh*dd)))*ima/4*reshape(qq,numel(qq),1);
%   ima/4*besselh(0,kh*sqrt(DD))*reshape(qq,numel(qq),1).*sqrt(wwtrg.');
end

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function vv = LOCAL_evalpot(xx,C,uu,params,ww,potname)

n  = size(C,2);
m  = size(xx,2);
kh = params(3);

X_g1  = xx(1,:)'*ones(1,n);
X_g2  = xx(2,:)'*ones(1,n);
X_dg1 = zeros(size(X_g1));
X_dg2 = zeros(size(X_g2));
Y_g1  = ones(m,1)*C(1,:);
Y_g2  = ones(m,1)*C(4,:);
Y_dg1 = ones(m,1)*C(2,:);
Y_dg2 = ones(m,1)*C(5,:);
ww    = ones(m,1)*ww;

EVAL = LOCAL_eval_kernel(X_g1,Y_g1,X_g2,Y_g2,Y_dg1,Y_dg2,X_dg1,X_dg2,kh,potname);
EVAL = EVAL.*sqrt(ww);      
vv   = EVAL*uu;

return

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function vv = LOCAL_evalpot_nowei(xx,C,uu,params,ww,potname)

n  = size(C,2);
m  = size(xx,2);
kh = params(3);

X_g1  = xx(1,:)'*ones(1,n);
X_g2  = xx(2,:)'*ones(1,n);
X_dg1 = zeros(size(X_g1));
X_dg2 = zeros(size(X_g2));
Y_g1  = ones(m,1)*C(1,:);
Y_g2  = ones(m,1)*C(4,:);
Y_dg1 = ones(m,1)*C(2,:);
Y_dg2 = ones(m,1)*C(5,:);
ww    = ones(m,1)*ww;

EVAL = LOCAL_eval_kernel(X_g1,Y_g1,X_g2,Y_g2,Y_dg1,Y_dg2,X_dg1,X_dg2,kh,potname);
EVAL = EVAL.*ww;      
vv   = EVAL*uu;

return

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [tt,ww] = LOCAL_get_gauss_nodes(tt_panels,Ngau)

npanels = length(tt_panels)-1;
tt      = zeros(1,npanels*Ngau);
ww      = zeros(1,npanels*Ngau);
[t_ref,w_ref] = LOCAL_lgwt(Ngau,0,1);
t_ref         = t_ref(end:(-1):1);
w_ref         = w_ref(end:(-1):1);
for i = 1:npanels
  h       = tt_panels(i+1) - tt_panels(i);
  ind     = (i-1)*Ngau + (1:Ngau);
  tt(ind) = tt_panels(i) + h*t_ref;
  ww(ind) = h*w_ref;
end

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Set up nodes and weights for singular quadrature when 
% evaluating nodes in the same panel
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [tt_sing,ww_sing] = LOCAL_get_gauss_singnodes(tt_panels,Ngau)


npanels = length(tt_panels)-1;
if Ngau == 10
[xx, ww] = singQuad; % xx and ww are 10*20 matrices
Nlege = 20;
elseif (Ngau == 16)
    [xx,ww] = singQuad16;
    Nlege = 16;
end

nn = Ngau*Nlege;

tt_sing = zeros(1,nn*npanels);
ww_sing = zeros(1,nn*npanels);

for i = 1:npanels
  b = tt_panels(i+1);
  a = tt_panels(i);
  for j = 1:Ngau
    ind = (i-1)*nn+(j-1)*Nlege+1:(i-1)*nn+j*Nlege;
    tt_sing(ind) = (b+a)/2 + (b-a)/2*xx(j,:);
    ww_sing(ind) = (b-a)/2*ww(j,:);
  end 
end

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Set up nodes and weights for near singular quadrature when
% evaluating neighboring panel
% 
% First situation: the singularity is to the left of the panel
% that we are constructing the quadrature for.  That is, we need
% the quadrature rule for the panel to the right of the unknown  
% we are dealing with.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function[tt_neighRht, ww_neighRht] = LOCAL_get_gauss_neighRht(tt_panels,tt,t_sta,t_end,Ngau)

% right now this only works for the
% interval [0,1] 
% need to change to [-1,1]
%  VERIFY THIS IS CORRECT WITH
% BREMER CODE.
npanels = length(tt_panels)-1;
if (Ngau == 10)
    nn = 240;
    nnear = 24;
elseif (Ngau == 16)
    nnear = 48;
    nn = Ngau*nnear;
end
tt_neighRht = zeros(1,nn*npanels);
ww_neighRht = zeros(1,nn*npanels);

for i = 2:npanels
  b = tt_panels(i+1);
  a = tt_panels(i);
  for j = 1:Ngau
    ind1 = ((i-1)-1)*nn+(j-1)*nnear+1:((i-1)-1)*nn+j*nnear;
    ind2 = ((i-1)-1)*Ngau+j;
    if (Ngau == 10)
    [xx, ww] = neighQuad(a, b, tt(ind2), 'left', t_sta, t_end);
    tt_neighRht(ind1) = a + (b-a)*xx.'; % 24*1 column vector
    ww_neighRht(ind1) = (b-a)*ww.';           % 24*1 column vector
    elseif (Ngau == 16)
        [xx,ww] = neighQuad16;
    tt_neighRht(ind1) = (b+a)/2 + (b-a)/2*xx.'; % 24*1 column vector
    ww_neighRht(ind1) = (b-a)/2*ww.';           % 24*1 column vector
    end
  end
end

% We must treat the last panel differently depending on if the contour's
% endpoints meet each other.  If they don't we just use the standard
% quadrature.
a = tt_panels(1);
b = tt_panels(2);
for j = 1:Ngau
  ind1 = (npanels-1)*nn+(j-1)*nnear+1:(npanels-1)*nn+j*nnear;
  ind2 = (npanels-1)*Ngau+j;
%   [xx, ww] = neighQuad(a, b, tt(ind2), 'left', t_sta, t_end);
    if (Ngau == 10)
    [xx, ww] = neighQuad(a, b, tt(ind2), 'left', t_sta, t_end);
  tt_neighRht(ind1) = a + (b-a)*xx.';
  ww_neighRht(ind1) = (b-a)*ww.';
    elseif (Ngau == 16)
        [xx,ww] = neighQuad16;
    tt_neighRht(ind1) = (b+a)/2+(b-a)/2*xx.';
    ww_neighRht(ind1) = (b-a)/2*ww.';
    end
end

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Second situation: the singularity is to the right of the panel
% that we are constructing the quadrature for.  That is, we need
% the quadrature rule for the panel to the left of the unknown  
% we are dealing with.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function[tt_neighLft, ww_neighLft] = LOCAL_get_gauss_neighLft(tt_panels,tt,t_sta,t_end, Ngau)

npanels = length(tt_panels)-1;
if (Ngau == 10)
    nn = 240;
    nnear = 24;
elseif (Ngau == 16)
    nnear = 48;
    nn = Ngau*nnear;
end

tt_neighLft = zeros(1,nn*npanels);
ww_neighLft = zeros(1,nn*npanels);


for i = 1:npanels-1
  b = tt_panels(i+1);
  a = tt_panels(i);
  for j = 1:Ngau
    ind1 = ((i+1)-1)*nn+(j-1)*nnear+1:((i+1)-1)*nn+j*nnear;
    ind2 = ((i+1)-1)*Ngau+j;
    if (Ngau == 10)
    [xx, ww] = neighQuad(a, b, tt(ind2), 'right', t_sta, t_end);
    xx = xx(end:-1:1);
    xx = -xx+1;
    ww = ww(end:-1:1);
    tt_neighLft(ind1) = a+ (b-a)*xx;
    ww_neighLft(ind1) = (b-a)*ww;
    elseif (Ngau == 16)
        [xx,ww] = neighQuad16;
%     xx = xx(end:-1:1);
%     xx = -xx+1;
%     ww = ww(end:-1:1);
    tt_neighLft(ind1) = (a+b)/2+ (b-a)/2*xx;
    ww_neighLft(ind1) = (b-a)/2*ww;
    end
  end
end

% We must treat the last panel differently depending on if the contour's
% endpoints meet each other.  If they don't we just use the standard
% quadrature.
a = tt_panels(npanels);
b = tt_panels(npanels+1);
for j = 1:Ngau
  ind1 = (j-1)*nnear+1:j*nnear;
  ind2 = j;
%   [xx, ww] = neighQuad(a, b, tt(ind2), 'right', t_sta, t_end);
    if (Ngau == 10)
    [xx, ww] = neighQuad(a, b, tt(ind2), 'right', t_sta, t_end);
  xx = xx(end:-1:1);
  xx = -xx+1;
  ww = ww(end:-1:1);
  tt_neighLft(ind1) = a + (b-a)*xx;
  ww_neighLft(ind1) = (b-a)*ww;
    elseif (Ngau == 16)
        [xx,ww] = neighQuad16;
%   xx = xx(end:-1:1);
%   xx = -xx+1;
%   ww = ww(end:-1:1);
  tt_neighLft(ind1) = (b+a)/2 + (b-a)/2*xx;
  ww_neighLft(ind1) = (b-a)/2*ww;
    end
end


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [x,w] = LOCAL_lgwt(N,a,b)

% lgwt.m
%
% This script is for computiNgau definite integrals usiNgau Legendre-Gauss 
% Quadrature. Computes the Legendre-Gauss nodes and weights  on an interval
% [a,b] with truncation order N
%
% Suppose you have a continuous function f(x) which is defined on [a,b]
% which you can evaluate at any x in [a,b]. Simply evaluate it at all of
% the values contained in the x vector to obtain a vector f. Then compute
% the definite integral usiNgau sum(f.*w);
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
% usiNgau the recursion relation and the Newton-Raphson method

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



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [xtab, weight] = singQuad16()
% This is to get 16 modified quadrature nodes and weights
% output: 16 by 16 matrix for nodes; 16 by 16 matrix for weights


xtab   = zeros(16, 16);

weight = zeros(16, 16);

xtab(1,:) = [ 0.978573204154771971592910823538756342,...
         0.890700609255625534271340402434695673, ...
         0.751874547539155417321436345445918950, ...
         0.615276748634878415206991310967546570, ...
         0.461876818936976674140377926082861244, ...
         0.239040012101041861028812463957759049, ...
        -0.962745485647381469563291358804605967e-02, ...
        -0.254582874102355435746066053603578877, ...
        -0.476570097853703015582464466609387300, ...
        -0.662402589240419661873044450269447192, ...
        -0.804947773622081268609522326050772362, ...
        -0.903125458936970154022112958202765370, ...
        -0.961175548094248211335135869871896884, ...
        -0.986793523937519594229997702069454417, ...
        -0.992536629513083809790625809704115065, ...
        -0.997903684465137283014926635492467702];
    
weight(1,:) = [0.546023487785160991518037110240939326e-01, ...
         0.118523479213417039650901745431533427, ...
         0.149510807617274207445725351458493634, ...
         0.125077145904709823469409913713785457, ...
         0.194074588413130217894506996827129912, ...
         0.242176725673296486467601483272870467, ...
         0.250576134676897375775655048993197277, ...
         0.236159198162094655870672756937161451, ...
         0.205611937118045143178039941942890111, ...
         0.164863186726200864494767851402448637, ...
         0.120058819198567724832471024070592914, ...
         0.770317409597462814746209888237395338e-01, ...
         0.404147936692985255564325298888619140e-01, ...
         0.121869794159597589027464819469837209e-01, ...
         0.441186264407417968853668955884585427e-02, ...
         0.472025182877161614610748470736873130e-02];

xtab(2,:) =[0.977115941369610445043659671695337177, ...
         0.881783569553580479246072419112032926, ...
         0.719598218227322544611585876100351552, ...
         0.505342719055598696456460281959350075, ...
         0.258005847378945672158344680927827522, ...
        -0.150330512719831592528222389930863365e-02, ...
        -0.252777181546129891383294264262798029, ...
        -0.478165142821170840189441779696955014, ...
        -0.664548456980717631954718165533951159, ...
        -0.804348012218997600107780587086575340, ...
        -0.895466185060781909087281562332049753, ...
        -0.939775809886237937163053535598405783, ...
        -0.950260551066882630213272002973299429, ...
        -0.963548951882687527241650403956191249, ...
        -0.981255391393111759499487596411456510, ...
        -0.995877261509457602061459909994996019 ];

weight(2,:) =  [0.584560264867174165433794051408815454e-01, ...
         0.130767248986568006331302695922232530, ...
         0.191106274592185585963160746283934252, ...
         0.234201407519209780969567909439122467, ...
         0.256946344754386004336912408671016202, ...
         0.258632352355902662187752172441447810, ...
         0.240943372386143229785833402381820856, ...
         0.207628644392512123345455395809412943, ...
         0.163874796542219853478353965095259353, ...
         0.115399017243827254884379718629260597, ...
         0.672026592111206667098066654120414581e-01, ...
         0.220510395106358167513982678281768236e-01, ...
         0.860844744884818189321548604712622583e-02, ...
         0.163935091839497053644600834227076402e-01, ...
         0.176064137006903857408903413386772008e-01, ...
         0.101824456850833257141313361368834304e-01 ];

xtab(3,:) = [0.976113773639853843467280324081268467, ...
         0.876715856535118080098366571333150680, ...
         0.708053461783400978621090169822413857, ...
         0.486224616686767922475924857600271398, ...
         0.231878258522608211055426995542858368, ...
        -0.322869692203128231334411690576756223e-01, ...
        -0.284149891956730418779324507405137052, ...
        -0.504556101120847114685707517601103639, ...
        -0.679066375550959935760663706036030820, ...
        -0.798663272649630201323850706271268812, ...
        -0.859157999792497359571842133962073192, ...
        -0.875644120877345961026151607713689457, ...
        -0.899704037268111261881466056670476528, ...
        -0.933804213248244541603770796545663430, ...
        -0.968749418408122521603273115575655380, ...
        -0.993522241323002969451869724694276928];
    
weight(3,:) = [0.610033639600310080532376967660535962e-01, ...
         0.136218916085833773494753926911825778, ...
         0.198386321735820388977211775310050381, ...
         0.241787672422605924249858049134865598, ...
         0.263077228908752064896552263170647955, ...
         0.261525577294830414207234135779448427, ...
         0.238977753698293754355049019052888921, ...
         0.199415490503931898662921799286612241, ...
         0.148112874034746103861396745815192638, ...
         0.904089996462600124724532421092673488e-01, ...
         0.307143186839715517918603797670775581e-01, ...
         0.158731728399808636498806129583769316e-01, ...
         0.302468264236655409952798967502306143e-01, ...
         0.362949829061391834612149916578193854e-01, ...
         0.316883274157104082686944244022915940e-01, ...
         0.162681734394271086024010411273577158e-01];
     
xtab(4,:) = [0.975184251910116407804017558128424705, ...
         0.872103267762398125981819721819836287, ...
         0.697938063187568185228102007422702280, ...
         0.470557706191248025728039021214640440, ...
         0.212860339675051091191873660589944577, ...
        -0.500036358234232441966475708453774410e-01, ...
        -0.293539663478685734271385509572525393, ...
        -0.496607303597499858679482464590699156, ...
        -0.643812541127619467056309715919579943, ...
        -0.728275000954923595285769887583867673, ...
        -0.757688933373811502469530462266399270, ...
        -0.786167670771383927666371890266909719, ...
        -0.836679654740831287769559120939080366, ...
        -0.897362534723264569173302729902380861, ...
        -0.953479863083762429006792687292611550, ...
        -0.990615591103067683359388039903242456];
     
weight(4,:) = [0.633559265075683929969624086598787428e-01, ...
         0.141054356209435917273629527365833565, ...
         0.204257297672029592046939972846136024, ...
         0.246640160606557720577680042467272592, ...
         0.264513434187028866570140474673762819, ...
         0.257086648867260815602561463855278149, ...
         0.226423593295220691996474150597396227, ...
         0.177103869800761601508944143991536195, ...
         0.116090635797786651762161409048523216, ...
         0.535771078087111910460534706308203992e-01, ...
         0.172953885425184077826693538984481546e-01, ...
         0.412084289369761716177888509704695821e-01, ...
         0.578951903740602703457493841061922871e-01, ...
         0.609567058368825460671695901527976494e-01, ...
         0.488051793605129579262949189704442330e-01, ...
         0.237360761966882048787808377652094696e-01];
    
xtab(5,:) = [0.974847475624976052206572549494031131, ...
         0.870521116468740980710657922034099503, ...
         0.694874955991999783153783780006209600, ...
         0.466983433864106153580956250636114761, ...
         0.211294576009742370754840728639444651, ...
        -0.453058733600502621354840089367567843e-01, ...
        -0.276534631595543063788663677342844183, ...
        -0.459434999117391898072032500953011696, ...
        -0.576401308222012760974660731082512352, ...
        -0.620649507486949069274183708505107332, ...
        -0.657153199848690024842325355399046187, ...
        -0.723239789423060931801269052986781475, ...
        -0.805510942290964416631995932910284626, ...
        -0.887489227071762966229400489611574734, ...
        -0.953034282334901086743517404781856510, ...
        -0.991140710587361427250357517283293387];
    
weight(5,:) = [0.641980255014258507364247371545588694e-01, ...
         0.142581966679782502558341386594298166, ...
         0.205488246693230408268847031538227840, ...
         0.246170477599517576013761248169022289, ...
         0.260674523601136555766240273227758026, ...
         0.248099516368273654369868116533852523, ...
         0.210497344822237781343635746730574951, ...
         0.152352614503097830804078731869923231, ...
         0.796518129631033177755323130822923349e-01, ...
         0.230882368326806878425585609532649710e-01, ...
         0.534398605119643424793797071255906621e-01, ...
         0.767467500744515024986771422002396236e-01, ...
         0.849910941985667688194292228815290857e-01, ...
         0.761922026954619284536222828784091194e-01, ...
         0.529902977412860131713984753278774343e-01, ...
         0.228370292137832790982050237325902935e-01];
     
xtab(6,:) = [0.975236227299297312003594075137229654, ...
         0.872713117120578668007170209587306684, ...
         0.700879225889234920539947471267603093, ...
         0.479711152837996785199315549069328766, ...
         0.234802352509171772329910359658132269, ...
        -0.574302688459907539567551623162843414e-02, ...
        -0.214592198269552824365708085509242142, ...
        -0.368258393024358261612835465725445583, ...
        -0.449737183886260375129988107472180875, ...
        -0.479832212363270403044918283416989939, ...
        -0.536695077151795635103355452874860852, ...
        -0.624745669171416692734756277621878205, ...
        -0.731360314945340449154582751822879785, ...
        -0.839258172844782493114581369831997989, ...
        -0.929651412220174733011423155867997419, ...
        -0.986095639871148336389329778360186689];
     
weight(6,:) = [0.631837992319678644290077237887363540e-01, ...
         0.139897671275792898549020985149821324, ...
         0.200395733605736468070957871047635637, ...
         0.237622384786927477419228634713088120, ...
         0.247455495542861091450833056993240075, ...
         0.229027770716732446792494046619118227, ...
         0.184713162533614099231020812749833273, ...
         0.119742139496371735138114079529832771, ...
         0.426920025185604203726139029190330837e-01, ...
         0.376143601332263490223873288459767337e-01, ...
         0.740371818946719459321631954765974404e-01, ...
         0.999055198522253979012348379911823489e-01, ...
         0.110386574755110999662786093959709316, ...
         0.102211821694545722819558546869423197, ...
         0.757707766709629473445432313289296123e-01, ...
         0.353436052906921358640356520178455149e-01];

xtab(7,:) = [0.975962186281390397149777049094841958, ...
         0.876727465318677599499478439322398902, ...
         0.711541500668762305246138999853156150, ...
         0.501474375054782829479069994911440607, ...
         0.273344733957248896236666786726553166, ...
         0.562510955074756544806453571567369837e-01, ...
        -0.122138431136207249668282872531599783, ...
        -0.239026206112377238113372098100990850, ...
        -0.286206356885683836879448878154979696, ...
        -0.342096163365025955462123210938426894, ...
        -0.444931020536273895111325379345637917, ...
        -0.578236276174780161322773212672740702, ...
        -0.720648594496021221726216589742996023, ...
        -0.849222415727828619945855681249687345, ...
        -0.943477671996458130856733033060267692, ...
        -0.991130013387523684803079179167598567];

weight(7,:) = [0.612987785806545006176248055699339420e-01, ...
         0.135085889178413379202299179680753133, ...
         0.191725066554079497644376785049634069, ...
         0.223880836884936163631381332394599095, ...
         0.227465681407023174956576971985952546, ...
         0.202050999296665689673085403196895598, ...
         0.150887428844310174689666760546464750, ...
         0.801359666278304746671370367286233179e-01, ...
         0.326343614432558212398069841646514412e-01, ...
         0.816923243002158683826841052356392949e-01, ...
         0.121312359202789679205412695112370294, ...
         0.141678266096028767957392159828263026, ...
         0.139255493675992547379101584797193262, ...
         0.114398514517728785133955495122363040, ...
         0.718550872458347356097728439593936380e-01, ...
         0.246429461442407400097258566272704791e-01];
    
xtab(8,:) =[0.979267633221131854160162649455702114, ....
         0.893755259125092358446552514338248637, ....
         0.751689086071522478992369252217839074, ....
         0.571537709667336305211628108748320148, ....
         0.376571396698270374397647847081780924, ....
         0.191716661196753909810940776018054301, ....
         0.403394957903039158108281339916751683e-01, ....
        -0.585392346705179164992676512243396623e-01, ....
        -0.100609151077494024049089367473869342, ....
        -0.164476327452508838963052794475973325, ....
        -0.282860153448165504110912249019559847, ....
        -0.438895551668279765745127977788755102, ....
        -0.610267988929974230165314341569270089, ....
        -0.772433138484947126162652121023183707, ....
        -0.902152191865348799155409374055718467, ....
        -0.980855994930376094526848439379513084];

weight(8,:) = [0.528603926698657581934621446217011267e-01, ...
         0.116321544800326342988651449077499311, ...
         0.164686610715808939808830449719620931, ...
         0.191684450634646201146134512700479776, ...
         0.194039007525776657316441275596646490, ...
         0.171727889541655156784280400856791022, ...
         0.127827576569838881796279294345013866, ...
         0.674890130420844976822092431979203629e-01, ...
         0.357366592906339338578728545433389705e-01, ...
         0.933861326140506780832884420789120636e-01, ...
         0.140570553497711174507215776899550745, ...
         0.167725384727559119878630289305320460, ...
         0.170868810952827438449157261214019600, ...
         0.149531384053630081746649979484652053, ...
         0.106763776099984642394599619610324804, ...
         0.487808132636004953662970067482061453e-01];
     
xtab(9,:) = [0.980855994930376094526848450422675496, ...
         0.902152191865348799155409427609958252, ...
         0.772433138484947126162652233227243081, ...
         0.610267988929974230165314502567426257, ...
         0.438895551668279765745128151229223027, ...
         0.282860153448165504110912385386908978, ...
         0.164476327452508838963052860013317061, ...
         0.100609151077494024049089374524498223, ...
         0.585392346705179164992676447645167310e-01, ...
        -0.403394957903039158108281523016592592e-01, ...
        -0.191716661196753909810940809107674306, ...
        -0.376571396698270374397647890107871754, ...
        -0.571537709667336305211628151179317739, ...
        -0.751689086071522478992369283630713076, ...
        -0.893755259125092358446552530039783280, ...
        -0.979267633221131854160162652780977511];
      
weight(9,:) = [ 0.487808132636004953662969789458958561e-01, ...
         0.106763776099984642394599565253479786, ...
         0.149531384053630081746649921015658701, ...
         0.170868810952827438449157226745241932, ...
         0.167725384727559119878630301379586691, ...
         0.140570553497711174507215836444933486, ...
         0.933861326140506780832885158097789719e-01, ...
         0.357366592906339338578728880840423784e-01, ...
         0.674890130420844976822092507280679912e-01, ...
         0.127827576569838881796279308861513655, ...
         0.171727889541655156784280414509836255, ...
         0.194039007525776657316441280797697919, ...
         0.191684450634646201146134506333590825, ...
         0.164686610715808939808830435066789858, ...
         0.116321544800326342988651433720015237, ...
         0.528603926698657581934621363038687465e-01];
     
xtab(10,:) = [0.991130013387523684803080923192266304, ...
         0.943477671996458130856737101389577346, ...
         0.849222415727828619945860155329805918, ...
         0.720648594496021221726220626112355963, ...
         0.578236276174780161322776346811257022, ...
         0.444931020536273895111327344867578024, ...
         0.342096163365025955462124028571322397, ...
         0.286206356885683836879448957221209283, ...
         0.239026206112377238113372073379207938, ...
         0.122138431136207249668282850523467956, ...
        -0.562510955074756544806453778262258292e-01, ...
        -0.273344733957248896236666804839297981, ...
        -0.501474375054782829479070008937301701, ...
        -0.711541500668762305246139008821973278, ...
        -0.876727465318677599499478443442011779, ...
        -0.975962186281390397149777049931768874 ];

weight(10,:) =[0.246429461442407400097225168181669412e-01, ...
         0.718550872458347356097717123469849061e-01, ...
         0.114398514517728785133955616204982075, ...
         0.139255493675992547379102288317947906, ...
         0.141678266096028767957393231518812311, ...
         0.121312359202789679205413913206193667, ...
         0.816923243002158683826851103556915693e-01, ...
         0.326343614432558212398073704540303922e-01, ...
         0.801359666278304746671370249902216340e-01, ...
         0.150887428844310174689666759371925444, ...
         0.202050999296665689673085401386962753, ...
         0.227465681407023174956576968636581719, ...
         0.223880836884936163631381327666850222, ...
         0.191725066554079497644376779867237727, ...
         0.135085889178413379202299175400951996, ...
         0.612987785806545006176248034564572706e-01 ];
     
xtab(11,:) = [0.986095639871148336389334668013506350, ...
         0.929651412220174733011448062959284279, ...
         0.839258172844782493114637838238512161, ...
         0.731360314945340449154671576254305619, ...
         0.624745669171416692734859449176567427, ...
         0.536695077151795635103436350728602024, ...
         0.479832212363270403044948342817856041, ...
         0.449737183886260375129990464400772243, ...
         0.368258393024358261612838227459683279, ...
         0.214592198269552824365711689845342694, ...
         0.574302688459907539567976981304008752e-02, ...
        -0.234802352509171772329906061539146388, ...
        -0.479711152837996785199311927469744164, ...
        -0.700879225889234920539945042858588251, ...
        -0.872713117120578668007169066054831602, ...
        -0.975236227299297312003593840208743045 ];
weight(11,:) = [0.353436052906921358640231916826454429e-01, ...
         0.757707766709629473445163042968704413e-01, ...
         0.102211821694545722819524097312119842, ...
         0.110386574755110999662759069087101992, ...
         0.999055198522253979012367518820257100e-01, ...
         0.740371818946719459322051682891321921e-01, ...
         0.376143601332263490224388639354481628e-01, ...
         0.426920025185604203726169064464954755e-01, ...
         0.119742139496371735138113346503412478, ...
         0.184713162533614099231019978553095488, ...
         0.229027770716732446792493652784434398, ...
         0.247455495542861091450833381688727844, ...
         0.237622384786927477419229627170666196, ...
         0.200395733605736468070959190994568320, ...
         0.139897671275792898549022153773948241, ...
         0.631837992319678644290083155993067351e-01 ];

xtab(12,:) = [0.991140710587361427250091508990640750, ...
         0.953034282334901086742596943878562041, ...
         0.887489227071762966228149569519446409, ...
         0.805510942290964416630847976236139755, ...
         0.723239789423060931800499798552076909, ...
         0.657153199848690024841999372639607983, ...
         0.620649507486949069274154930442526918, ...
         0.576401308222012760974689854615788658, ...
         0.459434999117391898072107070705727069, ...
         0.276534631595543063788790412854594841, ...
         0.453058733600502621356458799658609772e-01, ...
        -0.211294576009742370754674622914468947, ...
        -0.466983433864106153580817142177179149, ...
        -0.694874955991999783153691569586435545, ...
        -0.870521116468740980710614945206586030, ...
        -0.974847475624976052206563776102528655 ];

weight(12,:) = [0.228370292137832790988119518950505375e-01, ...
         0.529902977412860131719567727930883257e-01, ...
         0.761922026954619284537184452068674097e-01, ...
         0.849910941985667688191557587184871979e-01, ...
         0.767467500744515024982290429279473937e-01, ...
         0.534398605119643424789818218803194040e-01, ...
         0.230882368326806878424000414210589919e-01, ...
         0.796518129631033177755004130479066273e-01, ...
         0.152352614503097830804025483913816765, ...
         0.210497344822237781343588745250328911, ...
         0.248099516368273654369847224717431132, ...
         0.260674523601136555766252712962584932, ...
         0.246170477599517576013800817620522911, ...
         0.205488246693230408268898219077001383, ...
         0.142581966679782502558385675842681735, ...
         0.641980255014258507364468727249113501e-01 ];

xtab(13,:) = [0.990615591103067683361614484273369268, ...
         0.953479863083762429015838652353494625, ...
         0.897362534723264569187014034177388150, ...
         0.836679654740831287780984738715980645, ...
         0.786167670771383927669879551260747970, ...
         0.757688933373811502467831334637756035, ...
         0.728275000954923595191075206591259321, ...
         0.643812541127619466829320774323019067, ...
         0.496607303597499858391166857603577889, ...
         0.293539663478685733978545679710985643, ...
         0.500036358234232439346095071431629202e-01, ...
        -0.212860339675051091401808575152569244, ...
        -0.470557706191248025876092145989454904, ...
        -0.697938063187568185315436770874813622, ...
        -0.872103267762398126019617733557730180, ...
        -0.975184251910116407811438605837296288 ];

weight(13,:) = [0.237360761966882048734158379046993647e-01, ...
         0.488051793605129579193422568583186806e-01, ...
         0.609567058368825460656629269003951418e-01, ...
         0.578951903740602703516539904095839132e-01, ...
         0.412084289369761716283335864120429969e-01, ...
         0.172953885425184078007135527974068888e-01, ...
         0.535771078087111911962787802933080433e-01, ...
         0.116090635797786651860667447595714452, ...
         0.177103869800761601537458360393169574, ...
         0.226423593295220691980567696178495196, ...
         0.257086648867260815559101669017128267, ...
         0.264513434187028866511288162852660967, ...
         0.246640160606557720514601629331188415, ...
         0.204257297672029591990271521243600957, ...
         0.141054356209435917232574387229932445, ...
         0.633559265075683929780681945823575607e-01 ];

xtab(14,:) = [0.993522241323002969500213186658530163, ...
         0.968749418408122521814643295077145544, ...
         0.933804213248244541956124213812736926, ...
         0.899704037268111262199813228779652597, ...
         0.875644120877345961151564853794993834, ...
         0.859157999792497359603701618802631044, ...
         0.798663272649630201502180673166484361, ...
         0.679066375550959936175276967480647047, ...
         0.504556101120847115339122227040596315, ...
         0.284149891956730419596925528849308472, ...
         0.322869692203128239952162520748714153e-01, ...
        -0.231878258522608210275734272733874130, ...
        -0.486224616686767921875601086253576132, ...
        -0.708053461783400978244642697352757444, ...
        -0.876715856535118079928880340010933956, ...
        -0.976113773639853843433298242161650411 ];

weight(14,:) = [0.162681734394271084835173169809769274e-01, ...
         0.316883274157104080869957366839623093e-01, ...
         0.362949829061391833901003236233505926e-01, ...
         0.302468264236655411372037446394575298e-01, ...
         0.158731728399808638637201013391744661e-01, ...
         0.307143186839715517244542522615387866e-01, ...
         0.904089996462600122671675783006787552e-01, ...
         0.148112874034746103609197923935412204, ...
         0.199415490503931898450742477875441731, ...
         0.238977753698293754246535884707805111, ...
         0.261525577294830414228364943657249885, ...
         0.263077228908752065034558940689229505, ...
         0.241787672422605924461531703900869533, ...
         0.198386321735820389202788216840215847, ...
         0.136218916085833773673785979083816998, ...
         0.610033639600310081393348754808197276e-01 ];

xtab(15,:) = [0.995877261509457602581117024951103469, ...
         0.981255391393111761532990557037888192, ...
         0.963548951882687529904448709819444608, ...
         0.950260551066882631535417170934275195, ...
         0.939775809886237937644316806359856651, ...
         0.895466185060781912015157388454305650, ...
         0.804348012218997607182664578594447072, ...
         0.664548456980717643634195330783933564, ...
         0.478165142821170855660337684794762633, ...
         0.252777181546129908869007225951500286, ...
         0.150330512719833320394481289031463736e-02, ...
        -0.258005847378945657180577643009472359, ...
        -0.505342719055598685253123412220366844, ...
        -0.719598218227322537720725496653211420, ...
        -0.881783569553580476181143937418898660, ...
        -0.977115941369610444433044503435539244 ];

weight(15,:) = [0.101824456850833244728180592728566328e-01, ...
         0.176064137006903843216968021703708062e-01, ...
         0.163935091839497058306437386282054490e-01, ...
         0.860844744884818393462115750728566630e-02, ...
         0.220510395106358155734957143851411967e-01, ...
         0.672026592111206632262161683641296887e-01, ...
         0.115399017243827250286707157408345832, ...
         0.163874796542219849084559459973116922, ...
         0.207628644392512120320542674221379084, ...
         0.240943372386143228856185501507579857, ...
         0.258632352355902663508713740330475373, ...
         0.256946344754386007511290086741420620, ...
         0.234201407519209785184254288184133598, ...
         0.191106274592185590198758958823206679, ...
         0.130767248986568009596767682257154996, ...
         0.584560264867174180927288102251966792e-01 ];

xtab(16,:) = [0.997903684465137282991620155343650284, ...
         0.992536629513083809773363733573673167, ...
         0.986793523937519594087730710608698711, ...
         0.961175548094248209606863888830101566, ...
         0.903125458936970146985041736351834580, ...
         0.804947773622081248599469698923788282, ...
         0.662402589240419614913638038866858232, ...
         0.476570097853702916531981563963098037, ...
         0.254582874102355235223507306065168788, ...
         0.962745485647339517787721129618634580e-02, ...
        -0.239040012101042879247223478060106991, ...
        -0.461876818936979976111781925793850135, ...
        -0.615276748634884911562836183810801365, ...
        -0.751874547539157533185870344072180367, ...
        -0.890700609255625902013602585208939897, ...
        -0.978573204154772017398493744573847651 ];

weight(16,:) = [0.472025182877161616996510574320127376e-02, ...
         0.441186264407417962744745195486361513e-02, ...
         0.121869794159597594947976316227872154e-01, ...
         0.404147936692985284963022836761374325e-01, ...
         0.770317409597462898008273997164438595e-01, ...
         0.120058819198567743469770240033571739, ...
         0.164863186726200901506725525434447031, ...
         0.205611937118045214005463080188447762, ...
         0.236159198162094797705967915802325873, ...
         0.250576134676897706134417566878143047, ...
         0.242176725673297522833577410071028495, ...
         0.194074588413134352516906295161216431, ...
         0.125077145904708461547595463932110800, ...
         0.149510807617270564153623285835155456, ...
         0.118523479213416391767240837745617235, ...
         0.546023487785159707693725062045040764e-01 ];

xtab = fliplr(xtab);
weight = fliplr(weight);
     
return

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [xtab, weight] = singQuad()
% This is to get 20 modified quadrature nodes and weights
% output: 10 by 20 matrix for nodes; 10 by 20 matrix for weights

xtab   = zeros(10, 20);

weight = zeros(10, 20);

%%%%
xtab(1,1)  = -9.981629455677877e-01;
xtab(1,2)  = -9.915520723139890e-01;
xtab(1,3)  = -9.832812993252168e-01;
xtab(1,4)  = -9.767801773920733e-01;
xtab(1,5)  = -9.717169387169078e-01;
xtab(1,6)  = -9.510630103726074e-01;
xtab(1,7)  = -9.075765988474132e-01;
xtab(1,8)  = -8.382582352569804e-01;
xtab(1,9)  = -7.408522006801963e-01;
xtab(1,10) = -6.147619568252419e-01;
xtab(1,11) = -4.615244999958006e-01;
xtab(1,12) = -2.849772954295424e-01;
xtab(1,13) = -9.117593460489747e-02;
xtab(1,14) =  1.119089520342051e-01;
xtab(1,15) =  3.148842536644393e-01;
xtab(1,16) =  5.075733846631832e-01;
xtab(1,17) =  6.797470418157004e-01;
xtab(1,18) =  8.218833662202629e-01;
xtab(1,19) =  9.258924858821892e-01;
xtab(1,20) =  9.857595961761246e-01;

%%%%%
xtab(2,1)  = -9.954896691005256e-01;
xtab(2,2)  = -9.775532683688947e-01; 
xtab(2,3)  = -9.500346715183706e-01;
xtab(2,4)  = -9.192373372373420e-01;
xtab(2,5)  = -8.916563772395616e-01;
xtab(2,6)  = -8.727728136507039e-01;
xtab(2,7)  = -8.607963163061316e-01;
xtab(2,8)  = -8.201318720954396e-01;
xtab(2,9)  = -7.394732321355052e-01;
xtab(2,10) = -6.204853512352519e-01;
xtab(2,11) = -4.667290485167077e-01;
xtab(2,12) = -2.840823320902124e-01;
xtab(2,13) = -8.079364608026202e-02;
xtab(2,14) =  1.328455136645940e-01;
xtab(2,15) =  3.451233500669768e-01;
xtab(2,16) =  5.437321547508867e-01;
xtab(2,17) =  7.167077216635750e-01;
xtab(2,18) =  8.534299232009863e-01;
xtab(2,19) =  9.458275339169444e-01;
xtab(2,20) =  9.912353127269481e-01;

%%%%
xtab(3,1)  = -9.930122613589740e-01; 
xtab(3,2)  = -9.643941806993207e-01; 
xtab(3,3)  = -9.175869559770760e-01; 
xtab(3,4)  = -8.596474181980754e-01; 
xtab(3,5)  = -7.990442708271941e-01; 
xtab(3,6)  = -7.443700671611690e-01; 
xtab(3,7)  = -7.031684479828371e-01; 
xtab(3,8)  = -6.811221147275545e-01; 
xtab(3,9)  = -6.579449960254029e-01; 
xtab(3,10) = -5.949471688137100e-01; 
xtab(3,11) = -4.893032793226841e-01; 
xtab(3,12) = -3.441659232382107e-01; 
xtab(3,13) = -1.665388322404095e-01; 
xtab(3,14) =  3.344207582228461e-02; 
xtab(3,15) =  2.434356263087524e-01; 
xtab(3,16) =  4.498696863725133e-01; 
xtab(3,17) =  6.389777518528792e-01; 
xtab(3,18) =  7.978632877793501e-01; 
xtab(3,19) =  9.155180703268415e-01;
xtab(3,20) =  9.837258757826489e-01; 

%%%%
xtab(4,1)  = -9.903478871133073e-01; 
xtab(4,2)  = -9.504025146897784e-01; 
xtab(4,3)  = -8.834986023815121e-01; 
xtab(4,4)  = -7.974523551287549e-01; 
xtab(4,5)  = -7.022255002503461e-01; 
xtab(4,6)  = -6.087194789244920e-01;
xtab(4,7)  = -5.275278952351541e-01;
xtab(4,8)  = -4.677586540799037e-01; 
xtab(4,9)  = -4.360689210457623e-01; 
xtab(4,10) = -4.121945474875853e-01; 
xtab(4,11) = -3.494226766911471e-01; 
xtab(4,12) = -2.425993523586304e-01; 
xtab(4,13) = -9.646839923908594e-02; 
xtab(4,14) =  7.921243716767302e-02; 
xtab(4,15) =  2.715178194484646e-01; 
xtab(4,16) =  4.658440358656903e-01; 
xtab(4,17) =  6.472213975763533e-01; 
xtab(4,18) =  8.015601619414859e-01; 
xtab(4,19) =  9.168056007307982e-01; 
xtab(4,20) =  9.839468743284722e-01; 

%%%%
xtab(5,1)  = -9.883561797860961e-01;
xtab(5,2)  = -9.398305159297058e-01;
xtab(5,3)  = -8.572399919019390e-01;
xtab(5,4)  = -7.482086250804679e-01;
xtab(5,5)  = -6.228514167093102e-01;
xtab(5,6)  = -4.928317114329241e-01;
xtab(5,7)  = -3.702771193724617e-01;
xtab(5,8)  = -2.666412108172461e-01;
xtab(5,9)  = -1.916083010783277e-01;
xtab(5,10) = -1.521937160593461e-01;
xtab(5,11) = -1.233125650067164e-01;
xtab(5,12) = -5.257959675044444e-02;
xtab(5,13) =  5.877314311857769e-02;
xtab(5,14) =  2.012559739993003e-01;
xtab(5,15) =  3.627988191760868e-01;
xtab(5,16) =  5.297121321076323e-01;
xtab(5,17) =  6.878399330187783e-01;
xtab(5,18) =  8.237603202215137e-01;
xtab(5,19) =  9.259297297557394e-01;
xtab(5,20) =  9.856881498392895e-01;

%%%%
xtab(6,1)  = -9.856881498392895e-01; 
xtab(6,2)  = -9.259297297557394e-01;
xtab(6,3)  = -8.237603202215137e-01;
xtab(6,4)  = -6.878399330187783e-01;
xtab(6,5)  = -5.297121321076323e-01;
xtab(6,6)  = -3.627988191760868e-01;
xtab(6,7)  = -2.012559739993003e-01;
xtab(6,8)  = -5.877314311857769e-02;
xtab(6,9)  =  5.257959675044444e-02;
xtab(6,10) =  1.233125650067164e-01;
xtab(6,11) =  1.521937160593461e-01;
xtab(6,12) =  1.916083010783277e-01;
xtab(6,13) =  2.666412108172461e-01;
xtab(6,14) =  3.702771193724617e-01;
xtab(6,15) =  4.928317114329241e-01;
xtab(6,16) =  6.228514167093102e-01;
xtab(6,17) =  7.482086250804679e-01;
xtab(6,18) =  8.572399919019390e-01;
xtab(6,19) =  9.398305159297058e-01;
xtab(6,20) =  9.883561797860961e-01;

%%%%
xtab(7,1)  = -9.839468743284722e-01;
xtab(7,2)  = -9.168056007307982e-01;
xtab(7,3)  = -8.015601619414859e-01;
xtab(7,4)  = -6.472213975763533e-01;
xtab(7,5)  = -4.658440358656903e-01;
xtab(7,6)  = -2.715178194484646e-01;
xtab(7,7)  = -7.921243716767302e-02;
xtab(7,8)  =  9.646839923908594e-02;
xtab(7,9)  =  2.425993523586304e-01;
xtab(7,10) =  3.494226766911471e-01;
xtab(7,11) =  4.121945474875853e-01;
xtab(7,12) =  4.360689210457623e-01;
xtab(7,13) =  4.677586540799037e-01;
xtab(7,14) =  5.275278952351541e-01;
xtab(7,15) =  6.087194789244920e-01;
xtab(7,16) =  7.022255002503461e-01;
xtab(7,17) =  7.974523551287549e-01;
xtab(7,18) =  8.834986023815121e-01;
xtab(7,19) =  9.504025146897784e-01;
xtab(7,20) =  9.903478871133073e-01;

%%%%
xtab(8,1)  = -9.837258757826489e-01;
xtab(8,2)  = -9.155180703268415e-01;
xtab(8,3)  = -7.978632877793501e-01;
xtab(8,4)  = -6.389777518528792e-01;
xtab(8,5)  = -4.498696863725133e-01;
xtab(8,6)  = -2.434356263087524e-01;
xtab(8,7)  = -3.344207582228461e-02;
xtab(8,8)  =  1.665388322404095e-01;
xtab(8,9)  =  3.441659232382107e-01;
xtab(8,10) =  4.893032793226841e-01;
xtab(8,11) =  5.949471688137100e-01;
xtab(8,12) =  6.579449960254029e-01;
xtab(8,13) =  6.811221147275545e-01;
xtab(8,14) =  7.031684479828371e-01;
xtab(8,15) =  7.443700671611690e-01;
xtab(8,16) =  7.990442708271941e-01;
xtab(8,17) =  8.596474181980754e-01;
xtab(8,18) =  9.175869559770760e-01;
xtab(8,19) =  9.643941806993207e-01;
xtab(8,20) =  9.930122613589740e-01;

%%%%
xtab(9,1)  = -9.912353127269481e-01;
xtab(9,2)  = -9.458275339169444e-01;
xtab(9,3)  = -8.534299232009863e-01;
xtab(9,4)  = -7.167077216635750e-01;
xtab(9,5)  = -5.437321547508867e-01;
xtab(9,6)  = -3.451233500669768e-01;
xtab(9,7)  = -1.328455136645940e-01;
xtab(9,8)  =  8.079364608026202e-02;
xtab(9,9)  =  2.840823320902124e-01;
xtab(9,10) =  4.667290485167077e-01;
xtab(9,11) =  6.204853512352519e-01;
xtab(9,12) =  7.394732321355052e-01;
xtab(9,13) =  8.201318720954396e-01;
xtab(9,14) =  8.607963163061316e-01;
xtab(9,15) =  8.727728136507039e-01;
xtab(9,16) =  8.916563772395616e-01;
xtab(9,17) =  9.192373372373420e-01;
xtab(9,18) =  9.500346715183706e-01;
xtab(9,19) =  9.775532683688947e-01;
xtab(9,20) =  9.954896691005256e-01;

%%%%
xtab(10,1)  = -9.857595961761246e-01;
xtab(10,2)  = -9.258924858821892e-01;
xtab(10,3)  = -8.218833662202629e-01;
xtab(10,4)  = -6.797470718157004e-01;
xtab(10,5)  = -5.075733846631832e-01;
xtab(10,6)  = -3.148842536644393e-01;
xtab(10,7)  = -1.119089520342051e-01;
xtab(10,8)  =  9.117593460489747e-02;
xtab(10,9)  =  2.849772954295424e-01;
xtab(10,10) =  4.615244999958006e-01;
xtab(10,11) =  6.147619568252419e-01;
xtab(10,12) =  7.408522006801963e-01;
xtab(10,13) =  8.382582352569804e-01;
xtab(10,14) =  9.075765988474132e-01;
xtab(10,15) =  9.510630103726074e-01;
xtab(10,16) =  9.717169387169078e-01;
xtab(10,17) =  9.767801773920733e-01;
xtab(10,18) =  9.832812993252168e-01;
xtab(10,19) =  9.915520723139890e-01;
xtab(10,20) =  9.981629455677877e-01;




%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
weight(1,1)  = 4.550772157144354e-03;
weight(1,2)  = 8.062764683328619e-03;
weight(1,3)  = 7.845621096866406e-03;
weight(1,4)  = 4.375212351185101e-03;
weight(1,5)  = 1.021414662954223e-02;
weight(1,6)  = 3.157199356768625e-02;
weight(1,7)  = 5.592493151946541e-02;
weight(1,8)  = 8.310260847601852e-02;
weight(1,9)  = 1.118164522164500e-01;
weight(1,10) = 1.401105427713687e-01;
weight(1,11) = 1.657233639623953e-01;
weight(1,12) = 1.863566566231937e-01;
weight(1,13) = 1.999093145144455e-01;
weight(1,14) = 2.046841584582030e-01;
weight(1,15) = 1.995580161940930e-01;
weight(1,16) = 1.841025430283230e-01;
weight(1,17) = 1.586456191174843e-01;
weight(1,18) = 1.242680229936124e-01;
weight(1,19) = 8.273794370795576e-02;
weight(1,20) = 3.643931593123844e-02;

%%%%
weight(2,1)  = 1.141744473788874e-02;
weight(2,2)  = 2.368593568061651e-02;
weight(2,3)  = 3.027205199814611e-02;
weight(2,4)  = 3.021809354380292e-02;
weight(2,5)  = 2.397183723558556e-02;
weight(2,6)  = 1.253574079839078e-02;
weight(2,7)  = 2.070840476545303e-02;
weight(2,8)  = 6.080709508468810e-02;
weight(2,9)  = 1.002402801599464e-01;
weight(2,10) = 1.371499151597280e-01;
weight(2,11) = 1.693838059093582e-01;
weight(2,12) = 1.945292086962893e-01;
weight(2,13) = 2.103223087093422e-01;
weight(2,14) = 2.149900928447852e-01;
weight(2,15) = 2.074984762344433e-01;
weight(2,16) = 1.877085225595498e-01;
weight(2,17) = 1.564543949958065e-01;
weight(2,18) = 1.156104890379952e-01;
weight(2,19) = 6.859369195724087e-02;
weight(2,20) = 2.390220989094312e-02;

%%%%
weight(3,1)  = 1.779185041193254e-02;
weight(3,2)  = 3.870503119897836e-02;
weight(3,3)  = 5.371120494602663e-02;
weight(3,4)  = 6.073467932536858e-02;
weight(3,5)  = 5.901993373645797e-02;
weight(3,6)  = 4.905519963921684e-02;
weight(3,7)  = 3.249237036645046e-02;
weight(3,8)  = 1.335394660596527e-02;
weight(3,9)  = 4.151626407911676e-02;
weight(3,10) = 8.451456165895121e-02;
weight(3,11) = 1.262522607368499e-01;
weight(3,12) = 1.628408264966550e-01;
weight(3,13) = 1.907085686614375e-01;
weight(3,14) = 2.071802230953481e-01;
weight(3,15) = 2.105274833603497e-01;
weight(3,16) = 2.000282912446872e-01;
weight(3,17) = 1.760212445284564e-01;
weight(3,18) = 1.399000904426490e-01;
weight(3,19) = 9.402669072995991e-02;
weight(3,20) = 4.161927873514264e-02;

%%%%
weight(4,1)  = 2.462513260640712e-02;
weight(4,2)  = 5.449201732062665e-02;
weight(4,3)  = 7.799498604905293e-02;
weight(4,4)  = 9.241688894090601e-02;
weight(4,5)  = 9.619882322938848e-02;
weight(4,6)  = 8.902783806614303e-02;
weight(4,7)  = 7.181973054766198e-02;
weight(4,8)  = 4.663017060126023e-02;
weight(4,9)  = 1.794303974050253e-02;
weight(4,10) = 4.061799823415495e-02;
weight(4,11) = 8.507517518447759e-02;
weight(4,12) = 1.277525783357134e-01;
weight(4,13) = 1.628510773009247e-01;
weight(4,14) = 1.863323765408308e-01;
weight(4,15) = 1.958227701927855e-01;
weight(4,16) = 1.903138548150517e-01;
weight(4,17) = 1.700731513381802e-01;
weight(4,18) = 1.365784674773513e-01;
weight(4,19) = 9.239595239693155e-02;
weight(4,20) = 4.103797108164931e-02;

%%%%
weight(5,1)  = 2.974603958509255e-02;
weight(5,2)  = 6.657945456889164e-02;
weight(5,3)  = 9.731775484182564e-02;
weight(5,4)  = 1.190433988432928e-01;
weight(5,5)  = 1.297088242013777e-01;
weight(5,6)  = 1.282900896966494e-01;
weight(5,7)  = 1.148917968875341e-01;
weight(5,8)  = 9.074932908233864e-02;
weight(5,9)  = 5.818196361216740e-02;
weight(5,10) = 2.224697059733435e-02;
weight(5,11) = 4.788826761346366e-02;
weight(5,12) = 9.237500180593534e-02;
weight(5,13) = 1.287410543031414e-01;
weight(5,14) = 1.541960911507042e-01;
weight(5,15) = 1.665885274544506e-01;
weight(5,16) = 1.648585116745725e-01;
weight(5,17) = 1.491408089644010e-01;
weight(5,18) = 1.207592726093190e-01;
weight(5,19) = 8.212177982524418e-02;
weight(5,20) = 3.657506268226379e-02;

%%%%
weight(6,1)  = 3.657506268226379e-02;
weight(6,2)  = 8.212177982524418e-02;
weight(6,3)  = 1.207592726093190e-01;
weight(6,4)  = 1.491408089644010e-01;
weight(6,5)  = 1.648585116745725e-01;
weight(6,6)  = 1.665885274544506e-01;
weight(6,7)  = 1.541960911507042e-01;
weight(6,8)  = 1.287410543031414e-01;
weight(6,9)  = 9.237500180593534e-02;
weight(6,10) = 4.788826761346366e-02;
weight(6,11) = 2.224697059733435e-02;
weight(6,12) = 5.818196361216740e-02;
weight(6,13) = 9.074932908233864e-02;
weight(6,14) = 1.148917968875341e-01;
weight(6,15) = 1.282900896966494e-01;
weight(6,16) = 1.297088242013777e-01;
weight(6,17) = 1.190433988432928e-01;
weight(6,18) = 9.731775484182564e-02;
weight(6,19) = 6.657945456889164e-02;
weight(6,20) = 2.974603958509255e-02;

%%%%
weight(7,1)  = 4.103797108164931e-02;
weight(7,2)  = 9.239595239693155e-02;
weight(7,3)  = 1.365784674773513e-01;
weight(7,4)  = 1.700731513381802e-01;
weight(7,5)  = 1.903138548150517e-01;
weight(7,6)  = 1.958227701927855e-01;
weight(7,7)  = 1.863323765408308e-01;
weight(7,8)  = 1.628510773009247e-01;
weight(7,9)  = 1.277525783357134e-01;
weight(7,10) = 8.507517518447759e-02;
weight(7,11) = 4.061799823415495e-02;
weight(7,12) = 1.794303974050253e-02;
weight(7,13) = 4.663017060126023e-02;
weight(7,14) = 7.181973054766198e-02;
weight(7,15) = 8.902783806614303e-02;
weight(7,16) = 9.619882322938848e-02;
weight(7,17) = 9.241688894090601e-02;
weight(7,18) = 7.799498604905293e-02;
weight(7,19) = 5.449201732062665e-02;
weight(7,20) = 2.462513260640712e-02;

%%%%
weight(8,1)  = 4.161927873514264e-02;
weight(8,2)  = 9.402669072995991e-02;
weight(8,3)  = 1.399000904426490e-01;
weight(8,4)  = 1.760212445284564e-01;
weight(8,5)  = 2.000282912446872e-01;
weight(8,6)  = 2.105274833603497e-01;
weight(8,7)  = 2.071802230953481e-01;
weight(8,8)  = 1.907085686614375e-01;
weight(8,9)  = 1.628408264966550e-01;
weight(8,10) = 1.262522607368499e-01;
weight(8,11) = 8.451456165895121e-02;
weight(8,12) = 4.151626407911676e-02;
weight(8,13) = 1.335394660596527e-02;
weight(8,14) = 3.249237036645046e-02;
weight(8,15) = 4.905519963921684e-02;
weight(8,16) = 5.901993373645797e-02;
weight(8,17) = 6.073467932536858e-02;
weight(8,18) = 5.371120494602663e-02;
weight(8,19) = 3.870503119897836e-02;
weight(8,20) = 1.779185041193254e-02;

%%%%
weight(9,1)  = 2.390220989094312e-02;
weight(9,2)  = 6.859369195724087e-02;
weight(9,3)  = 1.156104890379952e-01;
weight(9,4)  = 1.564543949958065e-01;
weight(9,5)  = 1.877085225595498e-01;
weight(9,6)  = 2.074984762344433e-01;
weight(9,7)  = 2.149900928447852e-01;
weight(9,8)  = 2.103223087093422e-01;
weight(9,9)  = 1.945292086962893e-01;
weight(9,10) = 1.693838059093582e-01;
weight(9,11) = 1.371499151597280e-01;
weight(9,12) = 1.002402801599464e-01;
weight(9,13) = 6.080709508468810e-02;
weight(9,14) = 2.070840476545303e-02;
weight(9,15) = 1.253574079839078e-02;
weight(9,16) = 2.397183723558556e-02;
weight(9,17) = 3.021809354380292e-02;
weight(9,18) = 3.027205199814611e-02;
weight(9,19) = 2.368593568061651e-02;
weight(9,20) = 1.141744473788874e-02;

%%%%
weight(10,1)  = 3.643931593123844e-02;
weight(10,2)  = 8.273794370795576e-02;
weight(10,3)  = 1.242680229936124e-01;
weight(10,4)  = 1.586456191174843e-01;
weight(10,5)  = 1.841025430283230e-01;
weight(10,6)  = 1.995580161940930e-01;
weight(10,7)  = 2.046841584582030e-01;
weight(10,8)  = 1.999093145144455e-01;
weight(10,9)  = 1.863566566231937e-01;
weight(10,10) = 1.657233639623953e-01;
weight(10,11) = 1.401105427713687e-01;
weight(10,12) = 1.118164522164500e-01;
weight(10,13) = 8.310260847601852e-02;
weight(10,14) = 5.592493151946541e-02;
weight(10,15) = 3.157199356768625e-02;
weight(10,16) = 1.021414662954223e-02;
weight(10,17) = 4.375212351185101e-03;
weight(10,18) = 7.845621096866406e-03;
weight(10,19) = 8.062764683328619e-03;
weight(10,20) = 4.550772157144354e-03;

return

function [tt, ww ] = neighQuad16()
tt =[        -0.999998383456287651025923182413377271, ...
        -0.999990479562628968697886732558839935, ...
        -0.999972220628021412589356804183674747, ...
        -0.999936191643795208376235747256584980, ...
        -0.999868316836984982216234949257331241, ...
        -0.999741386678717103413298796821455676, ...
        -0.999505562993421341261580940029404264, ...
        -0.999072047772991347020990472247819137, ...
        -0.998284710647012578830955246135214681, ...
        -0.996876183732070319607230251803927361, ...
        -0.994405895713641287484827111658367075, ...
        -0.990178749945213010667608363688868747, ...
        -0.983146080229951467208752266949904137, ...
        -0.971796219186293706549888963871365708, ...
        -0.954053681818128589917366736153607913, ...
        -0.927228637885604743492403820305021219, ...
        -0.888085293707308930287902830806465585, ...
        -0.833105954572072881527233601151044669, ...
        -0.758991771663008459824824280542766141, ...
        -0.663353831493666785885428135788196540, ...
        -0.545440453364470667996509299168508706, ...
        -0.406684519860392868763685913983120469, ...
        -0.250885711083683379951794593678764506, ...
        -0.839479354773748290850548552221164744e-01, ...	
         0.867876788814658172956574743194678080e-01, ...
         0.253483554877431876007200146496306589, ...
         0.408839702886869666636671054238150503, ...
         0.547025572224729435266140649422389011, ...
         0.664330602795414968612768282187987700, ...
         0.759406286272909931362575702412030644, ...
         0.833065344916884276538651733909351447, ...
         0.887724553117100851993883220281679287, ...
         0.926679912871430154464493584644983466, ...
         0.953427204449165414510555919805338557, ...
         0.971173961483844023251183283311843751, ...
         0.982582928132830281607244622508735607, ...
         0.989705887383952542909151136344527055, ...
         0.994034645768110047850048909644234950, ...
         0.996602734859317179262663945553552416, ...
         0.998095646389814291360279773214528758, ...
         0.998949698084438161029804263043468814, ...
         0.999432193870896280606610036135478128, ...
         0.999701613564878959764060954540399686, ...
         0.999849755968388456178204425097283630, ...
         0.999929243580250710841930025354909886, ...
         0.999970252954540576519390262059719637, ...
         0.999990070617992139705921187472294010, ...
         0.999998336183098066011876277595366112];

ww =     [0.426432282410706437778386340379209400e-05, ...
         0.121853578728824268354115400755482217e-04, ...
         0.255198798925193345691427264637856975e-04, ...
         0.487701198235972079084635348533461372e-04, ...
         0.913686774089782039685304607577593755e-04, ...
         0.170539128675063005916673896149175189e-03, ...
         0.315442632804504178818214930674638545e-03, ...
         0.576883965051991358439054118941800447e-03, ...
         0.104132263073513858151193215411181628e-02, ...
         0.184780153626762041210378175072693758e-02, ...
         0.320695753955186078781216375106018464e-02, ...
         0.542024804216764001088530381582852261e-02, ...
         0.889525971722169343016104872849069916e-02, ...
         0.141493636442459787503579413757645187e-01, ...
         0.217849545110555967272966797636390454e-01, ...
         0.324087121847930338594529925029466699e-01, ...
         0.464727030118468212157610092018486749e-01, ...
         0.640476880624630140050315527751817109e-01, ...
         0.845915095511426866460465820135136753e-01, ...
         0.106819246842669210901936596356146946, ...
         0.128771926505429887700116601662266317, ...
         0.148102173428109474446802299117522644, ...
         0.162500014279967374666469202646263352, ...
         0.170135892846524338112657609429799999, ...
         0.170011362021160413494449761334634780, ...
         0.162147753868259253726816440344025385, ...
         0.147581620886918945206588668687446556, ...
         0.128167560641142799961083857177532639, ...
         0.106221307832430449530850397034425566, ...
         0.840752832910764040040864102514269820e-01, ...
         0.636582598787489676242632958394093423e-01, ...
         0.462211782000228130634384913606786758e-01, ...
         0.322803865529710647155038976331008216e-01, ...
         0.217529413176248079288743140539459981e-01, ...
         0.141852760490548092814698996619279946e-01, ...
         0.897360625526010221678505819913550846e-02, ...
         0.551915302607850831448664234896852089e-02, ...
         0.330873927106147241171799959223347479e-02, ...
         0.194002464253942740737374321055251091e-02, ...
         0.111717995524103697270374415284455482e-02, ...
         0.634476213881222753792615557548699827e-03, ...
         0.356234736897728790501773109928482914e-03, ...
         0.197455545546963114972779510919302498e-03, ...
         0.107329581442069179691119608848125406e-03, ...
         0.565227400891686559953573441198453200e-04, ...
         0.282940854034499475496989369598004451e-04, ...
         0.129036495418207942914595159565806080e-04, ...
         0.440133906128786747600341699705915033e-05];
return



%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [tt, ww] = neighQuad (a, b, x0, flag, t_sta, t_end)

if (strcmp(flag, 'left') == 1)
  [tt, ww] = neigh_quad_sing_left(x0,a,b,t_end);
else
  [tt, ww] = neigh_quad_sing_right(x0,a,b,t_sta);  
end
return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [x w] = neigh_quad_sing_left(x0,a,b, end2)

if(x0 < a)
  d = (a - x0)/(b - a);
else
%   d = (1 - x0)/(b - a);
  d = (end2 - x0)/(b - a);
end

% Select the appropriate quadrature rule

if(d >= 1e-1)
    
  x(1,1) = 3.9162163294152522e-02;
  x(2,1) = 8.1352339835300810e-02;
  x(3,1) = 1.1234482113449940e-01;
  x(4,1) = 1.5959319839650299e-01;
  x(5,1) = 2.0857590278313490e-01;
  x(6,1) = 2.4262419620275599e-01;
  x(7,1) = 2.8861903125385219e-01;
  x(8,1) = 3.4690217623546749e-01;
  x(9,1) = 4.0729101015696112e-01;
  x(10,1) = 4.6640197225954422e-01;
  x(11,1) = 5.1821208178441125e-01;
  x(12,1) = 5.5013084367716536e-01;
  x(13,1) = 5.9703029808546082e-01;
  x(14,1) = 6.5484579603882087e-01;
  x(15,1) = 7.1195421261060055e-01;
  x(16,1) = 7.6079204209463402e-01;
  x(17,1) = 7.9530170511556841e-01;
  x(18,1) = 8.3039003415170876e-01;
  x(19,1) = 8.6127249190093935e-01;
  x(20,1) = 8.9540491280270795e-01;
  x(21,1) = 9.3159093691553585e-01;
  x(22,1) = 9.6217422490683557e-01;
  x(23,1) = 9.8436634463805994e-01;
  x(24,1) = 9.9700874258233985e-01;
  
  w(1,1) = 4.8807552969181163e-02;
  w(2,1) = 3.1960027851636111e-02;
  w(3,1) = 3.8834166425073618e-02;
  w(4,1) = 5.1488989921408199e-02;
  w(5,1) = 4.2193281487635327e-02;
  w(6,1) = 3.4206862136337890e-02;
  w(7,1) = 5.5124886807192387e-02;
  w(8,1) = 6.0071128098434179e-02;
  w(9,1) = 6.0223504794151797e-02;
  w(10,1) = 5.7350220044014778e-02;
  w(11,1) = 4.1679234171180683e-02;
  w(12,1) = 3.3460896288795998e-02;
  w(13,1) = 5.5747162184237961e-02;
  w(14,1) = 5.8478382433444727e-02;
  w(15,1) = 5.4641569900924739e-02;
  w(16,1) = 4.0921863437049608e-02;
  w(17,1) = 3.2837281660502253e-02;
  w(18,1) = 3.4382332734730951e-02;
  w(19,1) = 3.0225851922264180e-02;
  w(20,1) = 3.7007697012773802e-02;
  w(21,1) = 3.4102136793651622e-02;
  w(22,1) = 2.6657918852741928e-02;
  w(23,1) = 1.7544205263604291e-02;
  w(24,1) = 7.6622831043888671e-03;
    
elseif(d >= 1e-2)
    
  x(1,1) = 1.9405646169375811e-02;
  x(2,1) = 4.5454339923823389e-02;
  x(3,1) = 7.3788666043964196e-02;
  x(4,1) = 1.0541477180776060e-01;
  x(5,1) = 1.4129978884010000e-01;
  x(6,1) = 1.8223255678110811e-01;
  x(7,1) = 2.2872821212024080e-01;
  x(8,1) = 2.8091709255140412e-01;
  x(9,1) = 3.3843209622379700e-01;
  x(10,1) = 4.0031080312440781e-01;
  x(11,1) = 4.6486055716060248e-01;
  x(12,1) = 5.2907149942766873e-01;
  x(13,1) = 5.8296635573863753e-01;
  x(14,1) = 6.1283018899794772e-01;
  x(15,1) = 6.6060721562409619e-01;
  x(16,1) = 7.1394959661285184e-01;
  x(17,1) = 7.6778309149612445e-01;
  x(18,1) = 8.1873824233364501e-01;
  x(19,1) = 8.5870685517394962e-01;
  x(20,1) = 8.9068732855706445e-01;
  x(21,1) = 9.2677724921299032e-01;
  x(22,1) = 9.5921376525823820e-01;
  x(23,1) = 9.8309627127940080e-01;
  x(24,1) = 9.9676215461941475e-01;
  
  w(1,1) = 2.5140221760527950e-02;
  w(2,1) = 2.7035265305356469e-02;
  w(3,1) = 2.9808724876174850e-02;
  w(4,1) = 3.3606262378854890e-02;
  w(5,1) = 3.8296780834166093e-02;
  w(6,1) = 4.3656510457808370e-02;
  w(7,1) = 4.9358463223190457e-02;
  w(8,1) = 5.4959679240552103e-02;
  w(9,1) = 5.9911621987050842e-02;
  w(10,1) = 6.3569608622488893e-02;
  w(11,1) = 6.5068685524671183e-02;
  w(12,1) = 6.2195882352258938e-02;
  w(13,1) = 3.8899860416953098e-02;
  w(14,1) = 3.5734319319406210e-02;
  w(15,1) = 5.2963153683535227e-02;
  w(16,1) = 5.3690339999277588e-02;
  w(17,1) = 5.3407935733672821e-02;
  w(18,1) = 4.7047560139985602e-02;
  w(19,1) = 3.2765763017470681e-02;
  w(20,1) = 3.4491753118800268e-02;
  w(21,1) = 3.5601688482386713e-02;
  w(22,1) = 2.8573671511276610e-02;
  w(23,1) = 1.8940429424422010e-02;
  w(24,1) = 8.2919947702128263e-03;
    
elseif(d >= 1e-3)
    
  x(1,1) = 7.5710978172724274e-03;
  x(2,1) = 1.8006553259767862e-02;
  x(3,1) = 3.0039010045770399e-02;
  x(4,1) = 4.4628821479895747e-02;
  x(5,1) = 6.2957326180926060e-02;
  x(6,1) = 8.6440352419709127e-02;
  x(7,1) = 1.1661648093069200e-01;
  x(8,1) = 1.5466906283949020e-01;
  x(9,1) = 1.9995543466806151e-01;
  x(10,1) = 2.4346833591321190e-01;
  x(11,1) = 2.8008462741460288e-01;
  x(12,1) = 3.3685952578788880e-01;
  x(13,1) = 4.0444183598336481e-01;
  x(14,1) = 4.6850024936344559e-01;
  x(15,1) = 5.1850628170851543e-01;
  x(16,1) = 5.8113141449908456e-01;
  x(17,1) = 6.5457009914505848e-01;
  x(18,1) = 7.2765888614782237e-01;
  x(19,1) = 7.9606260775821680e-01;
  x(20,1) = 8.5720371834033549e-01;
  x(21,1) = 9.0913304850157750e-01;
  x(22,1) = 9.5031316495037377e-01;
  x(23,1) = 9.7957189637931630e-01;
  x(24,1) = 9.9610064791998265e-01;
  
  w(1,1) = 9.8780882013219194e-03;
  w(2,1) = 1.1093168194626741e-02;
  w(3,1) = 1.3133115813218800e-02;
  w(4,1) = 1.6242624420614700e-02;
  w(5,1) = 2.0651684629902141e-02;
  w(6,1) = 2.6577954068253199e-02;
  w(7,1) = 3.3990522990724269e-02;
  w(8,1) = 4.2082146128651701e-02;
  w(9,1) = 4.7325169740427969e-02;
  w(10,1) = 3.6184194158039223e-02;
  w(11,1) = 4.5473468405835778e-02;
  w(12,1) = 6.4631535752428165e-02;
  w(13,1) = 6.8591044578978078e-02;
  w(14,1) = 5.5899179359164511e-02;
  w(15,1) = 5.1992323183352847e-02;
  w(16,1) = 7.0898406444222614e-02;
  w(17,1) = 7.4274003314942397e-02;
  w(18,1) = 7.1253087369317264e-02;
  w(19,1) = 6.5136974746603377e-02;
  w(20,1) = 5.6822985468202643e-02;
  w(21,1) = 4.6780009245070989e-02;
  w(22,1) = 3.5384888866171228e-02;
  w(23,1) = 2.2997234830139549e-02;
  w(24,1) = 9.9935974147335790e-03;

elseif(d >= 1e-4)
    
  x(1,1) = 2.6259613715861529e-03;
  x(2,1) = 6.3093837723922604e-03;
  x(3,1) = 1.0732461334896970e-02;
  x(4,1) = 1.6451704996444019e-02;
  x(5,1) = 2.4338005117777960e-02;
  x(6,1) = 3.5825309259922937e-02;
  x(7,1) = 5.3158273721016620e-02;
  x(8,1) = 7.9173279036144836e-02;
  x(9,1) = 1.1620537074167080e-01;
  x(10,1) = 1.6481391644514490e-01;
  x(11,1) = 2.2319340884888000e-01;
  x(12,1) = 2.8645192938206410e-01;
  x(13,1) = 3.4667294911893998e-01;
  x(14,1) = 4.0761755355281082e-01;
  x(15,1) = 4.8009641075435350e-01;
  x(16,1) = 5.5941050092044597e-01;
  x(17,1) = 6.3953902923528572e-01;
  x(18,1) = 7.1674107821768773e-01;
  x(19,1) = 7.8828071279579393e-01;
  x(20,1) = 8.5193566758212969e-01;
  x(21,1) = 9.0586061772025794e-01;
  x(22,1) = 9.4855397557605670e-01;
  x(23,1) = 9.7885668740940590e-01;
  x(24,1) = 9.9596495069601620e-01;
  
  w(1,1) = 3.4419017371351201e-03;
  w(2,1) = 3.9787997947320700e-03;
  w(3,1) = 4.9584495056449801e-03;
  w(4,1) = 6.6208225019949943e-03;
  w(5,1) = 9.3854964681972224e-03;
  w(6,1) = 1.3965120524391779e-02;
  w(7,1) = 2.1193838324477961e-02;
  w(8,1) = 3.1249893088243021e-02;
  w(9,1) = 4.2914811689163439e-02;
  w(10,1) = 5.4008322782799240e-02;
  w(11,1) = 6.1974246743012149e-02;
  w(12,1) = 6.2972216261315703e-02;
  w(13,1) = 5.7949816367642230e-02;
  w(14,1) = 6.6505016144788057e-02;
  w(15,1) = 7.7163793732307334e-02;
  w(16,1) = 8.0478141227596042e-02;
  w(17,1) = 7.9178224349739715e-02;
  w(18,1) = 7.4776460960140553e-02;
  w(19,1) = 6.7934247656520591e-02;
  w(20,1) = 5.9068529689473029e-02;
  w(21,1) = 4.8531085589103150e-02;
  w(22,1) = 3.6662280597103192e-02;
  w(23,1) = 2.3808506495225361e-02;
  w(24,1) = 1.0341862392629450e-02;
 
elseif(d >= 1e-5)
    
  x(1,1) = 7.7594516792422596e-04;
  x(2,1) = 1.9528544101172860e-03;
  x(3,1) = 3.4290538321163949e-03;
  x(4,1) = 5.3011285402629130e-03;
  x(5,1) = 7.8781187752200669e-03;
  x(6,1) = 1.2055370509498290e-02;
  x(7,1) = 1.9658715120555569e-02;
  x(8,1) = 3.4033286419970471e-02;
  x(9,1) = 5.9474303059259569e-02;
  x(10,1) = 9.8735005435314396e-02;
  x(11,1) = 1.5188626819394130e-01;
  x(12,1) = 2.1717243251342591e-01;
  x(13,1) = 2.9199418787350928e-01;
  x(14,1) = 3.7346373532555299e-01;
  x(15,1) = 4.5867100184432880e-01;
  x(16,1) = 5.4480574169996843e-01;
  x(17,1) = 6.2921589819396184e-01;
  x(18,1) = 7.0944158438895866e-01;
  x(19,1) = 7.8324173286323207e-01;
  x(20,1) = 8.4861941413027586e-01;
  x(21,1) = 9.0384691493679381e-01;
  x(22,1) = 9.4748981501946228e-01;
  x(23,1) = 9.7842906629637472e-01;
  x(24,1) = 9.9588433705503709e-01;
  
  w(1,1) = 1.0495917339652630e-03;
  w(2,1) = 1.3149688557113290e-03;
  w(3,1) = 1.6514750725472960e-03;
  w(4,1) = 2.1356456844670289e-03;
  w(5,1) = 3.1650433828566359e-03;
  w(6,1) = 5.4795286886552743e-03;
  w(7,1) = 1.0288170029150960e-02;
  w(8,1) = 1.9232917856140071e-02;
  w(9,1) = 3.2126434387828542e-02;
  w(10,1) = 4.6386268500492288e-02;
  w(11,1) = 5.9606769230684441e-02;
  w(12,1) = 7.0523604054109429e-02;
  w(13,1) = 7.8634510902378357e-02;
  w(14,1) = 8.3817716985951571e-02;
  w(15,1) = 8.6127555540835246e-02;
  w(16,1) = 8.5699384671032636e-02;
  w(17,1) = 8.2710514996957682e-02;
  w(18,1) = 7.7366925678345216e-02;
  w(19,1) = 6.9900129377604606e-02;
  w(20,1) = 6.0566876696676798e-02;
  w(21,1) = 4.9648687067831689e-02;
  w(22,1) = 3.7450269579721772e-02;
  w(23,1) = 2.4297419818898550e-02;
  w(24,1) = 1.0549066161085200e-02;
    
elseif(d >= 1e-6)
    
  x(1,1) = 3.1263771873326371e-04;
  x(2,1) = 7.6712642690721880e-04;
  x(3,1) = 1.3595751605440770e-03;
  x(4,1) = 2.2383132857275580e-03;
  x(5,1) = 3.7702766235833260e-03;
  x(6,1) = 7.1465839560920482e-03;
  x(7,1) = 1.6355152505487192e-02;
  x(8,1) = 3.8280628551012413e-02;
  x(9,1) = 7.6289845002067591e-02;
  x(10,1) = 1.2942553361215950e-01;
  x(11,1) = 1.9498767557615540e-01;
  x(12,1) = 2.6938522978288559e-01;
  x(13,1) = 3.4697624416315381e-01;
  x(14,1) = 4.1227489288954910e-01;
  x(15,1) = 4.6624992022391448e-01;
  x(16,1) = 5.4214027371237838e-01;
  x(17,1) = 6.2488324136554119e-01;
  x(18,1) = 7.0532584967848400e-01;
  x(19,1) = 7.7988413132310486e-01;
  x(20,1) = 8.4615342751633782e-01;
  x(21,1) = 9.0223125249799763e-01;
  x(22,1) = 9.4658998123102767e-01;
  x(23,1) = 9.7805495638238105e-01;
  x(24,1) = 9.9581251491019274e-01;
  
  w(1,1) = 4.1364796828939599e-04;
  w(2,1) = 5.0687143874146492e-04;
  w(3,1) = 7.0089325278427784e-04;
  w(4,1) = 1.1102649229903520e-03;
  w(5,1) = 2.1201083859417611e-03;
  w(6,1) = 5.2490763432062153e-03;
  w(7,1) = 1.4508099389054049e-02;
  w(8,1) = 2.9877240293763430e-02;
  w(9,1) = 4.5932987178637183e-02;
  w(10,1) = 5.9876344755380208e-02;
  w(11,1) = 7.0659535193925468e-02;
  w(12,1) = 7.7299185627762612e-02;
  w(13,1) = 7.5566353401718300e-02;
  w(14,1) = 5.2341236383390367e-02;
  w(15,1) = 6.5321301253930472e-02;
  w(16,1) = 8.1882720801988398e-02;
  w(17,1) = 8.2373548822881615e-02;
  w(18,1) = 7.7957956645638926e-02;
  w(19,1) = 7.0765142720250765e-02;
  w(20,1) = 6.1457887414524057e-02;
  w(21,1) = 5.0443396413394029e-02;
  w(22,1) = 3.8078171184306321e-02;
  w(23,1) = 2.4715490111016258e-02;
  w(24,1) = 1.0732896727267580e-02;
    
elseif(d >= 1e-7)
    
  x(1,1) = 1.0192349063428630e-04;
  x(2,1) = 2.5060872276314473e-04;
  x(3,1) = 4.4614290053442851e-04;
  x(4,1) = 7.4228454212025229e-04;
  x(5,1) = 1.2891960911564559e-03;
  x(6,1) = 2.7392876680248511e-03;
  x(7,1) = 9.0751689699697085e-03;
  x(8,1) = 2.9680052345553581e-02;
  x(9,1) = 6.7817429799626086e-02;
  x(10,1) = 1.2177924744028050e-01;
  x(11,1) = 1.8866253784384709e-01;
  x(12,1) = 2.6506021558448362e-01;
  x(13,1) = 3.4651136083390799e-01;
  x(14,1) = 4.1783741974205357e-01;
  x(15,1) = 4.5976249825111831e-01;
  x(16,1) = 5.3480651114871569e-01;
  x(17,1) = 6.1946401531467277e-01;
  x(18,1) = 7.0134810041723539e-01;
  x(19,1) = 7.7703861756090820e-01;
  x(20,1) = 8.4422117689167941e-01;
  x(21,1) = 9.0102728362918350e-01;
  x(22,1) = 9.4594097827550006e-01;
  x(23,1) = 9.7779054865548765e-01;
  x(24,1) = 9.9576228710416503e-01;
  
  w(1,1) = 1.3497750517465961e-04;
  w(2,1) = 1.6634115501505060e-04;
  w(3,1) = 2.3287821115624240e-04;
  w(4,1) = 3.8047217797840629e-04;
  w(5,1) = 7.9303504529114495e-04;
  w(6,1) = 2.6006947224238540e-03;
  w(7,1) = 1.2122491135992520e-02;
  w(8,1) = 2.9467089757205859e-02;
  w(9,1) = 4.6477719606913902e-02;
  w(10,1) = 6.0953768890092332e-02;
  w(11,1) = 7.2248447258275589e-02;
  w(12,1) = 7.9864296038845650e-02;
  w(13,1) = 8.1432064629005457e-02;
  w(14,1) = 5.0405293570071348e-02;
  w(15,1) = 5.5921376510014179e-02;
  w(16,1) = 8.3980735726567154e-02;
  w(17,1) = 8.4025868702254855e-02;
  w(18,1) = 7.9222234901599520e-02;
  w(19,1) = 7.1779192516919638e-02;
  w(20,1) = 6.2275519994012721e-02;
  w(21,1) = 5.1084072127197580e-02;
  w(22,1) = 3.8547832793335922e-02;
  w(23,1) = 2.5014966508318130e-02;
  w(24,1) = 1.0861768014020671e-02;
    
elseif(d >= 1e-8)
    
  x(1,1) = 3.4217218322475930e-05;
  x(2,1) = 8.5339062554423803e-05;
  x(3,1) = 1.5635246161550110e-04;
  x(4,1) = 2.7466124015755258e-04;
  x(5,1) = 5.4086439312650623e-04;
  x(6,1) = 1.7823820964883331e-03;
  x(7,1) = 1.1012439120523651e-02;
  x(8,1) = 3.5531720248842852e-02;
  x(9,1) = 7.5541704354638015e-02;
  x(10,1) = 1.2957118949416491e-01;
  x(11,1) = 1.9532130377930890e-01;
  x(12,1) = 2.6996805457142220e-01;
  x(13,1) = 3.5036972813710898e-01;
  x(14,1) = 4.3308385964943669e-01;
  x(15,1) = 5.1418016804358779e-01;
  x(16,1) = 5.8950970162060934e-01;
  x(17,1) = 6.5827086723386141e-01;
  x(18,1) = 7.2525436178873204e-01;
  x(19,1) = 7.9141544856137203e-01;
  x(20,1) = 8.5283839358578439e-01;
  x(21,1) = 9.0596965368628779e-01;
  x(22,1) = 9.4846641245783025e-01;
  x(23,1) = 9.7878633131338544e-01;
  x(24,1) = 9.9594829751550973e-01;
  
  w(1,1) = 4.5597308424974529e-05;
  w(2,1) = 5.8403912559747450e-05;
  w(3,1) = 8.7615809006820404e-05;
  w(4,1) = 1.6172646662948720e-04;
  w(5,1) = 4.4335430351692131e-04;
  w(6,1) = 3.1161751113684419e-03;
  w(7,1) = 1.6554944137725951e-02;
  w(8,1) = 3.2425392564616018e-02;
  w(9,1) = 4.7344264639296772e-02;
  w(10,1) = 6.0326146035799520e-02;
  w(11,1) = 7.0699751873738476e-02;
  w(12,1) = 7.8069736212043647e-02;
  w(13,1) = 8.2163505981378684e-02;
  w(14,1) = 8.2612866570928076e-02;
  w(15,1) = 7.8834762166684447e-02;
  w(16,1) = 7.1572051253184013e-02;
  w(17,1) = 6.7030644687544175e-02;
  w(18,1) = 6.7061372737196298e-02;
  w(19,1) = 6.4499841163497343e-02;
  w(20,1) = 5.7754349590881972e-02;
  w(21,1) = 4.8126002390238801e-02;
  w(22,1) = 3.6614158693042242e-02;
  w(23,1) = 2.3863042034464630e-02;
  w(24,1) = 1.0382686955814110e-02;
    
elseif(d >= 1e-9)
    
  x(1,1) = 6.5389879388403741e-06;
  x(2,1) = 2.6134850758474131e-05;
  x(3,1) = 5.6641837206349909e-05;
  x(4,1) = 1.1793741143625690e-04;
  x(5,1) = 3.2991194313341279e-04;
  x(6,1) = 3.6268286075770012e-03;
  x(7,1) = 2.2651029065721549e-02;
  x(8,1) = 5.8967962316803402e-02;
  x(9,1) = 1.0924962778559230e-01;
  x(10,1) = 1.6667016894993930e-01;
  x(11,1) = 2.1968893858988001e-01;
  x(12,1) = 2.7703522600356167e-01;
  x(13,1) = 3.4831639282683291e-01;
  x(14,1) = 4.1532876648372602e-01;
  x(15,1) = 4.6956242196686082e-01;
  x(16,1) = 5.4211293189988408e-01;
  x(17,1) = 6.2388322120557071e-01;
  x(18,1) = 7.0418429722370812e-01;
  x(19,1) = 7.7888170075521101e-01;
  x(20,1) = 8.4538776370470448e-01;
  x(21,1) = 9.0171782519630062e-01;
  x(22,1) = 9.4629993859524020e-01;
  x(23,1) = 9.7793334851802494e-01;
  x(24,1) = 9.9578906871550088e-01;
  
  w(1,1) = 1.5003324210936069e-05;
  w(2,1) = 2.3672346542531578e-05;
  w(3,1) = 4.0072862467064047e-05;
  w(4,1) = 9.4977435014855053e-05;
  w(5,1) = 4.6190670379447273e-04;
  w(6,1) = 9.9853824638080364e-03;
  w(7,1) = 2.8057417446072569e-02;
  w(8,1) = 4.4041061030083983e-02;
  w(9,1) = 5.5484131728210720e-02;
  w(10,1) = 5.6932359963727260e-02;
  w(11,1) = 5.0873073760460019e-02;
  w(12,1) = 6.5937297183797816e-02;
  w(13,1) = 7.3356800089726143e-02;
  w(14,1) = 5.6750295007437349e-02;
  w(15,1) = 6.1179260275412539e-02;
  w(16,1) = 8.0048050670675497e-02;
  w(17,1) = 8.1969917670426051e-02;
  w(18,1) = 7.8002191272004071e-02;
  w(19,1) = 7.0971750775194936e-02;
  w(20,1) = 6.1711932950411719e-02;
  w(21,1) = 5.0686713197160053e-02;
  w(22,1) = 3.8277384238972659e-02;
  w(23,1) = 2.4850637627336199e-02;
  w(24,1) = 1.0792849733295159e-02;
    
elseif(d >= 1e-10)
    
  x(1,1) = 6.7255205597058249e-06;
  x(2,1) = 6.9864241527704613e-06;
  x(3,1) = 1.2173634167143661e-05;
  x(4,1) = 2.6777462196015291e-05;
  x(5,1) = 5.5970363488967408e-05;
  x(6,1) = 2.7293432809430770e-04;
  x(7,1) = 9.4455268062631405e-03;
  x(8,1) = 3.5567250251615418e-02;
  x(9,1) = 7.7655566681778102e-02;
  x(10,1) = 1.3368481506486621e-01;
  x(11,1) = 2.0115769176835499e-01;
  x(12,1) = 2.7727368543149788e-01;
  x(13,1) = 3.5901243626079260e-01;
  x(14,1) = 4.4300740352144619e-01;
  x(15,1) = 5.2473882195745103e-01;
  x(16,1) = 5.9610532387824200e-01;
  x(17,1) = 6.5473311312134086e-01;
  x(18,1) = 7.1922585196289512e-01;
  x(19,1) = 7.8742517890731023e-01;
  x(20,1) = 8.5058520127750448e-01;
  x(21,1) = 9.0478246178943234e-01;
  x(22,1) = 9.4790451317444480e-01;
  x(23,1) = 9.7857705888665825e-01;
  x(24,1) = 9.9591046923401993e-01;
  
  w(1,1) = 8.1283919139740394e-05;
  w(2,1) = -7.7739007357682818e-05;
  w(3,1) = 1.2873864996661929e-05;
  w(4,1) = 1.8955772519145259e-05;
  w(5,1) = 4.7325803521580759e-05;
  w(6,1) = 9.8579096153861615e-04;
  w(7,1) = 1.7568728972700540e-02;
  w(8,1) = 3.4394220179067722e-02;
  w(9,1) = 4.9441883617929699e-02;
  w(10,1) = 6.2197339349977919e-02;
  w(11,1) = 7.2280074369189387e-02;
  w(12,1) = 7.9449863912256877e-02;
  w(13,1) = 8.3476462881780109e-02;
  w(14,1) = 8.3804330201212071e-02;
  w(15,1) = 7.8327682096825058e-02;
  w(16,1) = 6.3007962252429398e-02;
  w(17,1) = 5.9234060145850531e-02;
  w(18,1) = 6.8342935638038102e-02;
  w(19,1) = 6.6603372044997264e-02;
  w(20,1) = 5.9119887510825517e-02;
  w(21,1) = 4.8935753105688942e-02;
  w(22,1) = 3.7082564386295092e-02;
  w(23,1) = 2.4114637846936179e-02;
  w(24,1) = 1.0480871566970199e-02;
    
elseif(d >= 1e-11)
    
  x(1,1) = 2.8287366948778861e-08;
  x(2,1) = 2.3022331575542120e-06;
  x(3,1) = 5.8535871434441779e-06;
  x(4,1) = 1.4515887700832440e-05;
  x(5,1) = 9.7119650992730306e-05;
  x(6,1) = 9.0047619673738477e-03;
  x(7,1) = 3.4420779240355463e-02;
  x(8,1) = 7.5439267815825425e-02;
  x(9,1) = 1.3003733563189129e-01;
  x(10,1) = 1.9551827728033841e-01;
  x(11,1) = 2.6836085466642950e-01;
  x(12,1) = 3.4300291787409010e-01;
  x(13,1) = 4.0850561078036213e-01;
  x(14,1) = 4.6601982704390849e-01;
  x(15,1) = 5.3361247456346994e-01;
  x(16,1) = 5.9852458001064734e-01;
  x(17,1) = 6.5640897196082759e-01;
  x(18,1) = 7.2166660242325653e-01;
  x(19,1) = 7.8937122413437411e-01;
  x(20,1) = 8.5188837820014185e-01;
  x(21,1) = 9.0556880888813440e-01;
  x(22,1) = 9.4831630978405290e-01;
  x(23,1) = 9.7874136927156075e-01;
  x(24,1) = 9.9594132036112282e-01;
  
  w(1,1) = 1.6656026867043249e-05;
  w(2,1) = 2.5774199240392510e-06;
  w(3,1) = 4.9579411127809750e-06;
  w(4,1) = 1.5370747029151069e-05;
  w(5,1) = 4.6400752397979950e-04;
  w(6,1) = 1.7056879381761890e-02;
  w(7,1) = 3.3497249141604728e-02;
  w(8,1) = 4.8202108721190927e-02;
  w(9,1) = 6.0545472863379760e-02;
  w(10,1) = 6.9843543881210571e-02;
  w(11,1) = 7.4987214970147736e-02;
  w(12,1) = 7.2406201450570834e-02;
  w(13,1) = 5.7749253101746931e-02;
  w(14,1) = 6.2385055548379559e-02;
  w(15,1) = 6.9403946770818417e-02;
  w(16,1) = 5.9108434834073853e-02;
  w(17,1) = 6.0597523214541898e-02;
  w(18,1) = 6.8233622377702086e-02;
  w(19,1) = 6.5938396640711633e-02;
  w(20,1) = 5.8530144202431460e-02;
  w(21,1) = 4.8492171009749833e-02;
  w(22,1) = 3.6774178211701147e-02;
  w(23,1) = 2.3925856428442020e-02;
  w(24,1) = 1.0401499396718739e-02;
    
elseif(d >= 1e-12)
    
  x(1,1) = 6.1470638795736640e-07;
  x(2,1) = 2.1029219849858349e-06;
  x(3,1) = 2.1883661174322891e-06;
  x(4,1) = 3.4826029426948802e-06;
  x(5,1) = 2.7680018886086359e-05;
  x(6,1) = 8.9427792157927843e-03;
  x(7,1) = 3.4322183642372529e-02;
  x(8,1) = 7.5309313280266202e-02;
  x(9,1) = 1.2989830485925721e-01;
  x(10,1) = 1.9540207971177029e-01;
  x(11,1) = 2.6829708704364269e-01;
  x(12,1) = 3.4295407040417020e-01;
  x(13,1) = 4.0803997552024218e-01;
  x(14,1) = 4.6525627981547918e-01;
  x(15,1) = 5.3332209992103252e-01;
  x(16,1) = 5.9869823694331248e-01;
  x(17,1) = 6.5647736006035107e-01;
  x(18,1) = 7.2151590320304182e-01;
  x(19,1) = 7.8920982107609405e-01;
  x(20,1) = 8.5176727778069861e-01;
  x(21,1) = 9.0549069956054984e-01;
  x(22,1) = 9.4827360173208231e-01;
  x(23,1) = 9.7872385934793138e-01;
  x(24,1) = 9.9593798528056765e-01;
  
  w(1,1) = 8.7637410950003307e-07;
  w(2,1) = 1.7846967962883731e-05;
  w(3,1) = -1.7953983959838259e-05;
  w(4,1) = 5.1175145671750247e-06;
  w(5,1) = 1.6988635492843899e-04;
  w(6,1) = 1.7019752166720321e-02;
  w(7,1) = 3.3460259725939093e-02;
  w(8,1) = 4.8179496221967121e-02;
  w(9,1) = 6.0551526647100451e-02;
  w(10,1) = 6.9883137308865917e-02;
  w(11,1) = 7.5046022754630667e-02;
  w(12,1) = 7.2309426748741107e-02;
  w(13,1) = 5.7059522597664288e-02;
  w(14,1) = 6.2650211808181616e-02;
  w(15,1) = 6.9936696945236951e-02;
  w(16,1) = 5.9371309869451293e-02;
  w(17,1) = 6.0265720208635673e-02;
  w(18,1) = 6.8152926963747529e-02;
  w(19,1) = 6.5968045906578024e-02;
  w(20,1) = 5.8574837581491943e-02;
  w(21,1) = 4.8532091993969767e-02;
  w(22,1) = 3.6804692141760187e-02;
  w(23,1) = 2.3945617017058531e-02;
  w(24,1) = 1.0410051528905111e-02;
    
elseif(d >= 1e-13)
    
  x(1,1) = 4.5237400152165080e-08;
  x(2,1) = 4.2818552335882792e-07;
  x(3,1) = 1.0369001531561590e-06;
  x(4,1) = 7.8258493257469075e-06;
  x(5,1) = 8.6174197239531122e-03;
  x(6,1) = 3.2688811636375992e-02;
  x(7,1) = 6.9884413914370433e-02;
  x(8,1) = 1.1422023076764420e-01;
  x(9,1) = 1.5964710818332811e-01;
  x(10,1) = 2.1353364189596200e-01;
  x(11,1) = 2.7811002752961511e-01;
  x(12,1) = 3.4333928033644567e-01;
  x(13,1) = 4.0199605955280271e-01;
  x(14,1) = 4.6564156794167871e-01;
  x(15,1) = 5.3348805488942497e-01;
  x(16,1) = 5.9432985289035423e-01;
  x(17,1) = 6.5629687378159240e-01;
  x(18,1) = 7.2503433446014975e-01;
  x(19,1) = 7.9288207377811359e-01;
  x(20,1) = 8.5461030487454659e-01;
  x(21,1) = 9.0737623107627052e-01;
  x(22,1) = 9.4932536598353467e-01;
  x(23,1) = 9.7916068012672586e-01;
  x(24,1) = 9.9602175739575660e-01;
  
  w(1,1) = 4.4181380823667880e-07;
  w(2,1) = 4.3891080586431201e-07;
  w(3,1) = 9.5395851507378659e-07;
  w(4,1) = 5.8239809472004843e-05;
  w(5,1) = 1.6344642635213010e-02;
  w(6,1) = 3.1296821887283180e-02;
  w(7,1) = 4.2124686175894800e-02;
  w(8,1) = 4.5051208977191913e-02;
  w(9,1) = 4.7690697800266843e-02;
  w(10,1) = 6.0385033827689512e-02;
  w(11,1) = 6.6953436726941803e-02;
  w(12,1) = 6.1632987128262373e-02;
  w(13,1) = 5.8777426243575133e-02;
  w(14,1) = 6.8000536377734400e-02;
  w(15,1) = 6.5169181035896473e-02;
  w(16,1) = 5.8537853759260752e-02;
  w(17,1) = 6.6393963256542510e-02;
  w(18,1) = 6.9487383240816963e-02;
  w(19,1) = 6.5388017033742682e-02;
  w(20,1) = 5.7615037516292503e-02;
  w(21,1) = 4.7613448595553103e-02;
  w(22,1) = 3.6070330972682661e-02;
  w(23,1) = 2.3456907208400709e-02;
  w(24,1) = 1.0195574027228540e-02;
    
elseif(d >= 1e-14)
    
  x(1,1) = 6.0259802828010197e-08;
  x(2,1) = 6.4112452629254725e-08;
  x(3,1) = 1.8628155294291291e-07;
  x(4,1) = 2.0291902089064219e-06;
  x(5,1) = 8.9028813070764993e-03;
  x(6,1) = 3.4200890351649117e-02;
  x(7,1) = 7.5086875259315941e-02;
  x(8,1) = 1.2958581230297750e-01;
  x(9,1) = 1.9504098151883351e-01;
  x(10,1) = 2.6797519678126042e-01;
  x(11,1) = 3.4285250621646890e-01;
  x(12,1) = 4.0809413694135482e-01;
  x(13,1) = 4.6466445119000088e-01;
  x(14,1) = 5.3280715172155013e-01;
  x(15,1) = 5.9785087496980005e-01;
  x(16,1) = 6.5212145233509644e-01;
  x(17,1) = 7.1349216706653362e-01;
  x(18,1) = 7.6793178964792841e-01;
  x(19,1) = 8.0297184872084026e-01;
  x(20,1) = 8.5511014358669346e-01;
  x(21,1) = 9.0673191020177668e-01;
  x(22,1) = 9.4877652132933721e-01;
  x(23,1) = 9.7889797965327363e-01;
  x(24,1) = 9.9596848386341985e-01;
  
  w(1,1) = 9.0793536164412342e-07;
  w(2,1) = -8.3903890427738055e-07;
  w(3,1) = 2.7824606774850160e-07;
  w(4,1) = 1.8211158813627250e-05;
  w(5,1) = 1.6958096506603210e-02;
  w(6,1) = 3.3363701460251451e-02;
  w(7,1) = 4.8078986817969710e-02;
  w(8,1) = 6.0476727232114787e-02;
  w(9,1) = 6.9867749061755344e-02;
  w(10,1) = 7.5156082331942875e-02;
  w(11,1) = 7.2642499040376105e-02;
  w(12,1) = 5.6725071684772609e-02;
  w(13,1) = 6.2203163645249637e-02;
  w(14,1) = 7.0323626522938054e-02;
  w(15,1) = 5.7427308047580138e-02;
  w(16,1) = 5.6440754545411517e-02;
  w(17,1) = 6.3186436661503906e-02;
  w(18,1) = 3.9459956104282282e-02;
  w(19,1) = 4.3242008847585271e-02;
  w(20,1) = 5.4782236956090968e-02;
  w(21,1) = 4.7408562508327722e-02;
  w(22,1) = 3.6333140635047508e-02;
  w(23,1) = 2.3727889170888208e-02;
  w(24,1) = 1.0330365886061449e-02;
   
else
    
    disp('Improper variable d selection')
    keyboard
    
end

% Set nodes and weights to their actual values

w = 2*x.*w;
x = x.^2;

% Convert quadrature rule to interval [a,b]

% x = a + (b - a)*x;
% w = (b - a)*w;

return


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function [x w] = neigh_quad_sing_right(x0,a,b, end1)

if(x0 > b)
  d = (x0 - b)/(b - a);
else
  d = (x0 - end1)/(b - a);
end

% Select the appropriate quadrature rule

if(d >= 1e-1)
    
  x(1,1) = 3.9162163294152522e-02;
  x(2,1) = 8.1352339835300810e-02;
  x(3,1) = 1.1234482113449940e-01;
  x(4,1) = 1.5959319839650299e-01;
  x(5,1) = 2.0857590278313490e-01;
  x(6,1) = 2.4262419620275599e-01;
  x(7,1) = 2.8861903125385219e-01;
  x(8,1) = 3.4690217623546749e-01;
  x(9,1) = 4.0729101015696112e-01;
  x(10,1) = 4.6640197225954422e-01;
  x(11,1) = 5.1821208178441125e-01;
  x(12,1) = 5.5013084367716536e-01;
  x(13,1) = 5.9703029808546082e-01;
  x(14,1) = 6.5484579603882087e-01;
  x(15,1) = 7.1195421261060055e-01;
  x(16,1) = 7.6079204209463402e-01;
  x(17,1) = 7.9530170511556841e-01;
  x(18,1) = 8.3039003415170876e-01;
  x(19,1) = 8.6127249190093935e-01;
  x(20,1) = 8.9540491280270795e-01;
  x(21,1) = 9.3159093691553585e-01;
  x(22,1) = 9.6217422490683557e-01;
  x(23,1) = 9.8436634463805994e-01;
  x(24,1) = 9.9700874258233985e-01;
  
  w(1,1) = 4.8807552969181163e-02;
  w(2,1) = 3.1960027851636111e-02;
  w(3,1) = 3.8834166425073618e-02;
  w(4,1) = 5.1488989921408199e-02;
  w(5,1) = 4.2193281487635327e-02;
  w(6,1) = 3.4206862136337890e-02;
  w(7,1) = 5.5124886807192387e-02;
  w(8,1) = 6.0071128098434179e-02;
  w(9,1) = 6.0223504794151797e-02;
  w(10,1) = 5.7350220044014778e-02;
  w(11,1) = 4.1679234171180683e-02;
  w(12,1) = 3.3460896288795998e-02;
  w(13,1) = 5.5747162184237961e-02;
  w(14,1) = 5.8478382433444727e-02;
  w(15,1) = 5.4641569900924739e-02;
  w(16,1) = 4.0921863437049608e-02;
  w(17,1) = 3.2837281660502253e-02;
  w(18,1) = 3.4382332734730951e-02;
  w(19,1) = 3.0225851922264180e-02;
  w(20,1) = 3.7007697012773802e-02;
  w(21,1) = 3.4102136793651622e-02;
  w(22,1) = 2.6657918852741928e-02;
  w(23,1) = 1.7544205263604291e-02;
  w(24,1) = 7.6622831043888671e-03;
    
elseif(d >= 1e-2)
    
  x(1,1) = 1.9405646169375811e-02;
  x(2,1) = 4.5454339923823389e-02;
  x(3,1) = 7.3788666043964196e-02;
  x(4,1) = 1.0541477180776060e-01;
  x(5,1) = 1.4129978884010000e-01;
  x(6,1) = 1.8223255678110811e-01;
  x(7,1) = 2.2872821212024080e-01;
  x(8,1) = 2.8091709255140412e-01;
  x(9,1) = 3.3843209622379700e-01;
  x(10,1) = 4.0031080312440781e-01;
  x(11,1) = 4.6486055716060248e-01;
  x(12,1) = 5.2907149942766873e-01;
  x(13,1) = 5.8296635573863753e-01;
  x(14,1) = 6.1283018899794772e-01;
  x(15,1) = 6.6060721562409619e-01;
  x(16,1) = 7.1394959661285184e-01;
  x(17,1) = 7.6778309149612445e-01;
  x(18,1) = 8.1873824233364501e-01;
  x(19,1) = 8.5870685517394962e-01;
  x(20,1) = 8.9068732855706445e-01;
  x(21,1) = 9.2677724921299032e-01;
  x(22,1) = 9.5921376525823820e-01;
  x(23,1) = 9.8309627127940080e-01;
  x(24,1) = 9.9676215461941475e-01;
  
  w(1,1) = 2.5140221760527950e-02;
  w(2,1) = 2.7035265305356469e-02;
  w(3,1) = 2.9808724876174850e-02;
  w(4,1) = 3.3606262378854890e-02;
  w(5,1) = 3.8296780834166093e-02;
  w(6,1) = 4.3656510457808370e-02;
  w(7,1) = 4.9358463223190457e-02;
  w(8,1) = 5.4959679240552103e-02;
  w(9,1) = 5.9911621987050842e-02;
  w(10,1) = 6.3569608622488893e-02;
  w(11,1) = 6.5068685524671183e-02;
  w(12,1) = 6.2195882352258938e-02;
  w(13,1) = 3.8899860416953098e-02;
  w(14,1) = 3.5734319319406210e-02;
  w(15,1) = 5.2963153683535227e-02;
  w(16,1) = 5.3690339999277588e-02;
  w(17,1) = 5.3407935733672821e-02;
  w(18,1) = 4.7047560139985602e-02;
  w(19,1) = 3.2765763017470681e-02;
  w(20,1) = 3.4491753118800268e-02;
  w(21,1) = 3.5601688482386713e-02;
  w(22,1) = 2.8573671511276610e-02;
  w(23,1) = 1.8940429424422010e-02;
  w(24,1) = 8.2919947702128263e-03;
    
elseif(d >= 1e-3)
    
  x(1,1) = 7.5710978172724274e-03;
  x(2,1) = 1.8006553259767862e-02;
  x(3,1) = 3.0039010045770399e-02;
  x(4,1) = 4.4628821479895747e-02;
  x(5,1) = 6.2957326180926060e-02;
  x(6,1) = 8.6440352419709127e-02;
  x(7,1) = 1.1661648093069200e-01;
  x(8,1) = 1.5466906283949020e-01;
  x(9,1) = 1.9995543466806151e-01;
  x(10,1) = 2.4346833591321190e-01;
  x(11,1) = 2.8008462741460288e-01;
  x(12,1) = 3.3685952578788880e-01;
  x(13,1) = 4.0444183598336481e-01;
  x(14,1) = 4.6850024936344559e-01;
  x(15,1) = 5.1850628170851543e-01;
  x(16,1) = 5.8113141449908456e-01;
  x(17,1) = 6.5457009914505848e-01;
  x(18,1) = 7.2765888614782237e-01;
  x(19,1) = 7.9606260775821680e-01;
  x(20,1) = 8.5720371834033549e-01;
  x(21,1) = 9.0913304850157750e-01;
  x(22,1) = 9.5031316495037377e-01;
  x(23,1) = 9.7957189637931630e-01;
  x(24,1) = 9.9610064791998265e-01;
  
  w(1,1) = 9.8780882013219194e-03;
  w(2,1) = 1.1093168194626741e-02;
  w(3,1) = 1.3133115813218800e-02;
  w(4,1) = 1.6242624420614700e-02;
  w(5,1) = 2.0651684629902141e-02;
  w(6,1) = 2.6577954068253199e-02;
  w(7,1) = 3.3990522990724269e-02;
  w(8,1) = 4.2082146128651701e-02;
  w(9,1) = 4.7325169740427969e-02;
  w(10,1) = 3.6184194158039223e-02;
  w(11,1) = 4.5473468405835778e-02;
  w(12,1) = 6.4631535752428165e-02;
  w(13,1) = 6.8591044578978078e-02;
  w(14,1) = 5.5899179359164511e-02;
  w(15,1) = 5.1992323183352847e-02;
  w(16,1) = 7.0898406444222614e-02;
  w(17,1) = 7.4274003314942397e-02;
  w(18,1) = 7.1253087369317264e-02;
  w(19,1) = 6.5136974746603377e-02;
  w(20,1) = 5.6822985468202643e-02;
  w(21,1) = 4.6780009245070989e-02;
  w(22,1) = 3.5384888866171228e-02;
  w(23,1) = 2.2997234830139549e-02;
  w(24,1) = 9.9935974147335790e-03;

elseif(d >= 1e-4)
    
  x(1,1) = 2.6259613715861529e-03;
  x(2,1) = 6.3093837723922604e-03;
  x(3,1) = 1.0732461334896970e-02;
  x(4,1) = 1.6451704996444019e-02;
  x(5,1) = 2.4338005117777960e-02;
  x(6,1) = 3.5825309259922937e-02;
  x(7,1) = 5.3158273721016620e-02;
  x(8,1) = 7.9173279036144836e-02;
  x(9,1) = 1.1620537074167080e-01;
  x(10,1) = 1.6481391644514490e-01;
  x(11,1) = 2.2319340884888000e-01;
  x(12,1) = 2.8645192938206410e-01;
  x(13,1) = 3.4667294911893998e-01;
  x(14,1) = 4.0761755355281082e-01;
  x(15,1) = 4.8009641075435350e-01;
  x(16,1) = 5.5941050092044597e-01;
  x(17,1) = 6.3953902923528572e-01;
  x(18,1) = 7.1674107821768773e-01;
  x(19,1) = 7.8828071279579393e-01;
  x(20,1) = 8.5193566758212969e-01;
  x(21,1) = 9.0586061772025794e-01;
  x(22,1) = 9.4855397557605670e-01;
  x(23,1) = 9.7885668740940590e-01;
  x(24,1) = 9.9596495069601620e-01;
  
  w(1,1) = 3.4419017371351201e-03;
  w(2,1) = 3.9787997947320700e-03;
  w(3,1) = 4.9584495056449801e-03;
  w(4,1) = 6.6208225019949943e-03;
  w(5,1) = 9.3854964681972224e-03;
  w(6,1) = 1.3965120524391779e-02;
  w(7,1) = 2.1193838324477961e-02;
  w(8,1) = 3.1249893088243021e-02;
  w(9,1) = 4.2914811689163439e-02;
  w(10,1) = 5.4008322782799240e-02;
  w(11,1) = 6.1974246743012149e-02;
  w(12,1) = 6.2972216261315703e-02;
  w(13,1) = 5.7949816367642230e-02;
  w(14,1) = 6.6505016144788057e-02;
  w(15,1) = 7.7163793732307334e-02;
  w(16,1) = 8.0478141227596042e-02;
  w(17,1) = 7.9178224349739715e-02;
  w(18,1) = 7.4776460960140553e-02;
  w(19,1) = 6.7934247656520591e-02;
  w(20,1) = 5.9068529689473029e-02;
  w(21,1) = 4.8531085589103150e-02;
  w(22,1) = 3.6662280597103192e-02;
  w(23,1) = 2.3808506495225361e-02;
  w(24,1) = 1.0341862392629450e-02;
 
elseif(d >= 1e-5)
    
  x(1,1) = 7.7594516792422596e-04;
  x(2,1) = 1.9528544101172860e-03;
  x(3,1) = 3.4290538321163949e-03;
  x(4,1) = 5.3011285402629130e-03;
  x(5,1) = 7.8781187752200669e-03;
  x(6,1) = 1.2055370509498290e-02;
  x(7,1) = 1.9658715120555569e-02;
  x(8,1) = 3.4033286419970471e-02;
  x(9,1) = 5.9474303059259569e-02;
  x(10,1) = 9.8735005435314396e-02;
  x(11,1) = 1.5188626819394130e-01;
  x(12,1) = 2.1717243251342591e-01;
  x(13,1) = 2.9199418787350928e-01;
  x(14,1) = 3.7346373532555299e-01;
  x(15,1) = 4.5867100184432880e-01;
  x(16,1) = 5.4480574169996843e-01;
  x(17,1) = 6.2921589819396184e-01;
  x(18,1) = 7.0944158438895866e-01;
  x(19,1) = 7.8324173286323207e-01;
  x(20,1) = 8.4861941413027586e-01;
  x(21,1) = 9.0384691493679381e-01;
  x(22,1) = 9.4748981501946228e-01;
  x(23,1) = 9.7842906629637472e-01;
  x(24,1) = 9.9588433705503709e-01;
  
  w(1,1) = 1.0495917339652630e-03;
  w(2,1) = 1.3149688557113290e-03;
  w(3,1) = 1.6514750725472960e-03;
  w(4,1) = 2.1356456844670289e-03;
  w(5,1) = 3.1650433828566359e-03;
  w(6,1) = 5.4795286886552743e-03;
  w(7,1) = 1.0288170029150960e-02;
  w(8,1) = 1.9232917856140071e-02;
  w(9,1) = 3.2126434387828542e-02;
  w(10,1) = 4.6386268500492288e-02;
  w(11,1) = 5.9606769230684441e-02;
  w(12,1) = 7.0523604054109429e-02;
  w(13,1) = 7.8634510902378357e-02;
  w(14,1) = 8.3817716985951571e-02;
  w(15,1) = 8.6127555540835246e-02;
  w(16,1) = 8.5699384671032636e-02;
  w(17,1) = 8.2710514996957682e-02;
  w(18,1) = 7.7366925678345216e-02;
  w(19,1) = 6.9900129377604606e-02;
  w(20,1) = 6.0566876696676798e-02;
  w(21,1) = 4.9648687067831689e-02;
  w(22,1) = 3.7450269579721772e-02;
  w(23,1) = 2.4297419818898550e-02;
  w(24,1) = 1.0549066161085200e-02;
    
elseif(d >= 1e-6)
    
  x(1,1) = 3.1263771873326371e-04;
  x(2,1) = 7.6712642690721880e-04;
  x(3,1) = 1.3595751605440770e-03;
  x(4,1) = 2.2383132857275580e-03;
  x(5,1) = 3.7702766235833260e-03;
  x(6,1) = 7.1465839560920482e-03;
  x(7,1) = 1.6355152505487192e-02;
  x(8,1) = 3.8280628551012413e-02;
  x(9,1) = 7.6289845002067591e-02;
  x(10,1) = 1.2942553361215950e-01;
  x(11,1) = 1.9498767557615540e-01;
  x(12,1) = 2.6938522978288559e-01;
  x(13,1) = 3.4697624416315381e-01;
  x(14,1) = 4.1227489288954910e-01;
  x(15,1) = 4.6624992022391448e-01;
  x(16,1) = 5.4214027371237838e-01;
  x(17,1) = 6.2488324136554119e-01;
  x(18,1) = 7.0532584967848400e-01;
  x(19,1) = 7.7988413132310486e-01;
  x(20,1) = 8.4615342751633782e-01;
  x(21,1) = 9.0223125249799763e-01;
  x(22,1) = 9.4658998123102767e-01;
  x(23,1) = 9.7805495638238105e-01;
  x(24,1) = 9.9581251491019274e-01;
  
  w(1,1) = 4.1364796828939599e-04;
  w(2,1) = 5.0687143874146492e-04;
  w(3,1) = 7.0089325278427784e-04;
  w(4,1) = 1.1102649229903520e-03;
  w(5,1) = 2.1201083859417611e-03;
  w(6,1) = 5.2490763432062153e-03;
  w(7,1) = 1.4508099389054049e-02;
  w(8,1) = 2.9877240293763430e-02;
  w(9,1) = 4.5932987178637183e-02;
  w(10,1) = 5.9876344755380208e-02;
  w(11,1) = 7.0659535193925468e-02;
  w(12,1) = 7.7299185627762612e-02;
  w(13,1) = 7.5566353401718300e-02;
  w(14,1) = 5.2341236383390367e-02;
  w(15,1) = 6.5321301253930472e-02;
  w(16,1) = 8.1882720801988398e-02;
  w(17,1) = 8.2373548822881615e-02;
  w(18,1) = 7.7957956645638926e-02;
  w(19,1) = 7.0765142720250765e-02;
  w(20,1) = 6.1457887414524057e-02;
  w(21,1) = 5.0443396413394029e-02;
  w(22,1) = 3.8078171184306321e-02;
  w(23,1) = 2.4715490111016258e-02;
  w(24,1) = 1.0732896727267580e-02;
    
elseif(d >= 1e-7)
    
  x(1,1) = 1.0192349063428630e-04;
  x(2,1) = 2.5060872276314473e-04;
  x(3,1) = 4.4614290053442851e-04;
  x(4,1) = 7.4228454212025229e-04;
  x(5,1) = 1.2891960911564559e-03;
  x(6,1) = 2.7392876680248511e-03;
  x(7,1) = 9.0751689699697085e-03;
  x(8,1) = 2.9680052345553581e-02;
  x(9,1) = 6.7817429799626086e-02;
  x(10,1) = 1.2177924744028050e-01;
  x(11,1) = 1.8866253784384709e-01;
  x(12,1) = 2.6506021558448362e-01;
  x(13,1) = 3.4651136083390799e-01;
  x(14,1) = 4.1783741974205357e-01;
  x(15,1) = 4.5976249825111831e-01;
  x(16,1) = 5.3480651114871569e-01;
  x(17,1) = 6.1946401531467277e-01;
  x(18,1) = 7.0134810041723539e-01;
  x(19,1) = 7.7703861756090820e-01;
  x(20,1) = 8.4422117689167941e-01;
  x(21,1) = 9.0102728362918350e-01;
  x(22,1) = 9.4594097827550006e-01;
  x(23,1) = 9.7779054865548765e-01;
  x(24,1) = 9.9576228710416503e-01;
  
  w(1,1) = 1.3497750517465961e-04;
  w(2,1) = 1.6634115501505060e-04;
  w(3,1) = 2.3287821115624240e-04;
  w(4,1) = 3.8047217797840629e-04;
  w(5,1) = 7.9303504529114495e-04;
  w(6,1) = 2.6006947224238540e-03;
  w(7,1) = 1.2122491135992520e-02;
  w(8,1) = 2.9467089757205859e-02;
  w(9,1) = 4.6477719606913902e-02;
  w(10,1) = 6.0953768890092332e-02;
  w(11,1) = 7.2248447258275589e-02;
  w(12,1) = 7.9864296038845650e-02;
  w(13,1) = 8.1432064629005457e-02;
  w(14,1) = 5.0405293570071348e-02;
  w(15,1) = 5.5921376510014179e-02;
  w(16,1) = 8.3980735726567154e-02;
  w(17,1) = 8.4025868702254855e-02;
  w(18,1) = 7.9222234901599520e-02;
  w(19,1) = 7.1779192516919638e-02;
  w(20,1) = 6.2275519994012721e-02;
  w(21,1) = 5.1084072127197580e-02;
  w(22,1) = 3.8547832793335922e-02;
  w(23,1) = 2.5014966508318130e-02;
  w(24,1) = 1.0861768014020671e-02;
    
elseif(d >= 1e-8)
    
  x(1,1) = 3.4217218322475930e-05;
  x(2,1) = 8.5339062554423803e-05;
  x(3,1) = 1.5635246161550110e-04;
  x(4,1) = 2.7466124015755258e-04;
  x(5,1) = 5.4086439312650623e-04;
  x(6,1) = 1.7823820964883331e-03;
  x(7,1) = 1.1012439120523651e-02;
  x(8,1) = 3.5531720248842852e-02;
  x(9,1) = 7.5541704354638015e-02;
  x(10,1) = 1.2957118949416491e-01;
  x(11,1) = 1.9532130377930890e-01;
  x(12,1) = 2.6996805457142220e-01;
  x(13,1) = 3.5036972813710898e-01;
  x(14,1) = 4.3308385964943669e-01;
  x(15,1) = 5.1418016804358779e-01;
  x(16,1) = 5.8950970162060934e-01;
  x(17,1) = 6.5827086723386141e-01;
  x(18,1) = 7.2525436178873204e-01;
  x(19,1) = 7.9141544856137203e-01;
  x(20,1) = 8.5283839358578439e-01;
  x(21,1) = 9.0596965368628779e-01;
  x(22,1) = 9.4846641245783025e-01;
  x(23,1) = 9.7878633131338544e-01;
  x(24,1) = 9.9594829751550973e-01;
  
  w(1,1) = 4.5597308424974529e-05;
  w(2,1) = 5.8403912559747450e-05;
  w(3,1) = 8.7615809006820404e-05;
  w(4,1) = 1.6172646662948720e-04;
  w(5,1) = 4.4335430351692131e-04;
  w(6,1) = 3.1161751113684419e-03;
  w(7,1) = 1.6554944137725951e-02;
  w(8,1) = 3.2425392564616018e-02;
  w(9,1) = 4.7344264639296772e-02;
  w(10,1) = 6.0326146035799520e-02;
  w(11,1) = 7.0699751873738476e-02;
  w(12,1) = 7.8069736212043647e-02;
  w(13,1) = 8.2163505981378684e-02;
  w(14,1) = 8.2612866570928076e-02;
  w(15,1) = 7.8834762166684447e-02;
  w(16,1) = 7.1572051253184013e-02;
  w(17,1) = 6.7030644687544175e-02;
  w(18,1) = 6.7061372737196298e-02;
  w(19,1) = 6.4499841163497343e-02;
  w(20,1) = 5.7754349590881972e-02;
  w(21,1) = 4.8126002390238801e-02;
  w(22,1) = 3.6614158693042242e-02;
  w(23,1) = 2.3863042034464630e-02;
  w(24,1) = 1.0382686955814110e-02;
    
elseif(d >= 1e-9)
    
  x(1,1) = 6.5389879388403741e-06;
  x(2,1) = 2.6134850758474131e-05;
  x(3,1) = 5.6641837206349909e-05;
  x(4,1) = 1.1793741143625690e-04;
  x(5,1) = 3.2991194313341279e-04;
  x(6,1) = 3.6268286075770012e-03;
  x(7,1) = 2.2651029065721549e-02;
  x(8,1) = 5.8967962316803402e-02;
  x(9,1) = 1.0924962778559230e-01;
  x(10,1) = 1.6667016894993930e-01;
  x(11,1) = 2.1968893858988001e-01;
  x(12,1) = 2.7703522600356167e-01;
  x(13,1) = 3.4831639282683291e-01;
  x(14,1) = 4.1532876648372602e-01;
  x(15,1) = 4.6956242196686082e-01;
  x(16,1) = 5.4211293189988408e-01;
  x(17,1) = 6.2388322120557071e-01;
  x(18,1) = 7.0418429722370812e-01;
  x(19,1) = 7.7888170075521101e-01;
  x(20,1) = 8.4538776370470448e-01;
  x(21,1) = 9.0171782519630062e-01;
  x(22,1) = 9.4629993859524020e-01;
  x(23,1) = 9.7793334851802494e-01;
  x(24,1) = 9.9578906871550088e-01;
  
  w(1,1) = 1.5003324210936069e-05;
  w(2,1) = 2.3672346542531578e-05;
  w(3,1) = 4.0072862467064047e-05;
  w(4,1) = 9.4977435014855053e-05;
  w(5,1) = 4.6190670379447273e-04;
  w(6,1) = 9.9853824638080364e-03;
  w(7,1) = 2.8057417446072569e-02;
  w(8,1) = 4.4041061030083983e-02;
  w(9,1) = 5.5484131728210720e-02;
  w(10,1) = 5.6932359963727260e-02;
  w(11,1) = 5.0873073760460019e-02;
  w(12,1) = 6.5937297183797816e-02;
  w(13,1) = 7.3356800089726143e-02;
  w(14,1) = 5.6750295007437349e-02;
  w(15,1) = 6.1179260275412539e-02;
  w(16,1) = 8.0048050670675497e-02;
  w(17,1) = 8.1969917670426051e-02;
  w(18,1) = 7.8002191272004071e-02;
  w(19,1) = 7.0971750775194936e-02;
  w(20,1) = 6.1711932950411719e-02;
  w(21,1) = 5.0686713197160053e-02;
  w(22,1) = 3.8277384238972659e-02;
  w(23,1) = 2.4850637627336199e-02;
  w(24,1) = 1.0792849733295159e-02;
    
elseif(d >= 1e-10)
    
  x(1,1) = 6.7255205597058249e-06;
  x(2,1) = 6.9864241527704613e-06;
  x(3,1) = 1.2173634167143661e-05;
  x(4,1) = 2.6777462196015291e-05;
  x(5,1) = 5.5970363488967408e-05;
  x(6,1) = 2.7293432809430770e-04;
  x(7,1) = 9.4455268062631405e-03;
  x(8,1) = 3.5567250251615418e-02;
  x(9,1) = 7.7655566681778102e-02;
  x(10,1) = 1.3368481506486621e-01;
  x(11,1) = 2.0115769176835499e-01;
  x(12,1) = 2.7727368543149788e-01;
  x(13,1) = 3.5901243626079260e-01;
  x(14,1) = 4.4300740352144619e-01;
  x(15,1) = 5.2473882195745103e-01;
  x(16,1) = 5.9610532387824200e-01;
  x(17,1) = 6.5473311312134086e-01;
  x(18,1) = 7.1922585196289512e-01;
  x(19,1) = 7.8742517890731023e-01;
  x(20,1) = 8.5058520127750448e-01;
  x(21,1) = 9.0478246178943234e-01;
  x(22,1) = 9.4790451317444480e-01;
  x(23,1) = 9.7857705888665825e-01;
  x(24,1) = 9.9591046923401993e-01;
  
  w(1,1) = 8.1283919139740394e-05;
  w(2,1) = -7.7739007357682818e-05;
  w(3,1) = 1.2873864996661929e-05;
  w(4,1) = 1.8955772519145259e-05;
  w(5,1) = 4.7325803521580759e-05;
  w(6,1) = 9.8579096153861615e-04;
  w(7,1) = 1.7568728972700540e-02;
  w(8,1) = 3.4394220179067722e-02;
  w(9,1) = 4.9441883617929699e-02;
  w(10,1) = 6.2197339349977919e-02;
  w(11,1) = 7.2280074369189387e-02;
  w(12,1) = 7.9449863912256877e-02;
  w(13,1) = 8.3476462881780109e-02;
  w(14,1) = 8.3804330201212071e-02;
  w(15,1) = 7.8327682096825058e-02;
  w(16,1) = 6.3007962252429398e-02;
  w(17,1) = 5.9234060145850531e-02;
  w(18,1) = 6.8342935638038102e-02;
  w(19,1) = 6.6603372044997264e-02;
  w(20,1) = 5.9119887510825517e-02;
  w(21,1) = 4.8935753105688942e-02;
  w(22,1) = 3.7082564386295092e-02;
  w(23,1) = 2.4114637846936179e-02;
  w(24,1) = 1.0480871566970199e-02;
    
elseif(d >= 1e-11)
    
  x(1,1) = 2.8287366948778861e-08;
  x(2,1) = 2.3022331575542120e-06;
  x(3,1) = 5.8535871434441779e-06;
  x(4,1) = 1.4515887700832440e-05;
  x(5,1) = 9.7119650992730306e-05;
  x(6,1) = 9.0047619673738477e-03;
  x(7,1) = 3.4420779240355463e-02;
  x(8,1) = 7.5439267815825425e-02;
  x(9,1) = 1.3003733563189129e-01;
  x(10,1) = 1.9551827728033841e-01;
  x(11,1) = 2.6836085466642950e-01;
  x(12,1) = 3.4300291787409010e-01;
  x(13,1) = 4.0850561078036213e-01;
  x(14,1) = 4.6601982704390849e-01;
  x(15,1) = 5.3361247456346994e-01;
  x(16,1) = 5.9852458001064734e-01;
  x(17,1) = 6.5640897196082759e-01;
  x(18,1) = 7.2166660242325653e-01;
  x(19,1) = 7.8937122413437411e-01;
  x(20,1) = 8.5188837820014185e-01;
  x(21,1) = 9.0556880888813440e-01;
  x(22,1) = 9.4831630978405290e-01;
  x(23,1) = 9.7874136927156075e-01;
  x(24,1) = 9.9594132036112282e-01;
  
  w(1,1) = 1.6656026867043249e-05;
  w(2,1) = 2.5774199240392510e-06;
  w(3,1) = 4.9579411127809750e-06;
  w(4,1) = 1.5370747029151069e-05;
  w(5,1) = 4.6400752397979950e-04;
  w(6,1) = 1.7056879381761890e-02;
  w(7,1) = 3.3497249141604728e-02;
  w(8,1) = 4.8202108721190927e-02;
  w(9,1) = 6.0545472863379760e-02;
  w(10,1) = 6.9843543881210571e-02;
  w(11,1) = 7.4987214970147736e-02;
  w(12,1) = 7.2406201450570834e-02;
  w(13,1) = 5.7749253101746931e-02;
  w(14,1) = 6.2385055548379559e-02;
  w(15,1) = 6.9403946770818417e-02;
  w(16,1) = 5.9108434834073853e-02;
  w(17,1) = 6.0597523214541898e-02;
  w(18,1) = 6.8233622377702086e-02;
  w(19,1) = 6.5938396640711633e-02;
  w(20,1) = 5.8530144202431460e-02;
  w(21,1) = 4.8492171009749833e-02;
  w(22,1) = 3.6774178211701147e-02;
  w(23,1) = 2.3925856428442020e-02;
  w(24,1) = 1.0401499396718739e-02;
    
elseif(d >= 1e-12)
    
  x(1,1) = 6.1470638795736640e-07;
  x(2,1) = 2.1029219849858349e-06;
  x(3,1) = 2.1883661174322891e-06;
  x(4,1) = 3.4826029426948802e-06;
  x(5,1) = 2.7680018886086359e-05;
  x(6,1) = 8.9427792157927843e-03;
  x(7,1) = 3.4322183642372529e-02;
  x(8,1) = 7.5309313280266202e-02;
  x(9,1) = 1.2989830485925721e-01;
  x(10,1) = 1.9540207971177029e-01;
  x(11,1) = 2.6829708704364269e-01;
  x(12,1) = 3.4295407040417020e-01;
  x(13,1) = 4.0803997552024218e-01;
  x(14,1) = 4.6525627981547918e-01;
  x(15,1) = 5.3332209992103252e-01;
  x(16,1) = 5.9869823694331248e-01;
  x(17,1) = 6.5647736006035107e-01;
  x(18,1) = 7.2151590320304182e-01;
  x(19,1) = 7.8920982107609405e-01;
  x(20,1) = 8.5176727778069861e-01;
  x(21,1) = 9.0549069956054984e-01;
  x(22,1) = 9.4827360173208231e-01;
  x(23,1) = 9.7872385934793138e-01;
  x(24,1) = 9.9593798528056765e-01;
  
  w(1,1) = 8.7637410950003307e-07;
  w(2,1) = 1.7846967962883731e-05;
  w(3,1) = -1.7953983959838259e-05;
  w(4,1) = 5.1175145671750247e-06;
  w(5,1) = 1.6988635492843899e-04;
  w(6,1) = 1.7019752166720321e-02;
  w(7,1) = 3.3460259725939093e-02;
  w(8,1) = 4.8179496221967121e-02;
  w(9,1) = 6.0551526647100451e-02;
  w(10,1) = 6.9883137308865917e-02;
  w(11,1) = 7.5046022754630667e-02;
  w(12,1) = 7.2309426748741107e-02;
  w(13,1) = 5.7059522597664288e-02;
  w(14,1) = 6.2650211808181616e-02;
  w(15,1) = 6.9936696945236951e-02;
  w(16,1) = 5.9371309869451293e-02;
  w(17,1) = 6.0265720208635673e-02;
  w(18,1) = 6.8152926963747529e-02;
  w(19,1) = 6.5968045906578024e-02;
  w(20,1) = 5.8574837581491943e-02;
  w(21,1) = 4.8532091993969767e-02;
  w(22,1) = 3.6804692141760187e-02;
  w(23,1) = 2.3945617017058531e-02;
  w(24,1) = 1.0410051528905111e-02;
    
elseif(d >= 1e-13)
    
  x(1,1) = 4.5237400152165080e-08;
  x(2,1) = 4.2818552335882792e-07;
  x(3,1) = 1.0369001531561590e-06;
  x(4,1) = 7.8258493257469075e-06;
  x(5,1) = 8.6174197239531122e-03;
  x(6,1) = 3.2688811636375992e-02;
  x(7,1) = 6.9884413914370433e-02;
  x(8,1) = 1.1422023076764420e-01;
  x(9,1) = 1.5964710818332811e-01;
  x(10,1) = 2.1353364189596200e-01;
  x(11,1) = 2.7811002752961511e-01;
  x(12,1) = 3.4333928033644567e-01;
  x(13,1) = 4.0199605955280271e-01;
  x(14,1) = 4.6564156794167871e-01;
  x(15,1) = 5.3348805488942497e-01;
  x(16,1) = 5.9432985289035423e-01;
  x(17,1) = 6.5629687378159240e-01;
  x(18,1) = 7.2503433446014975e-01;
  x(19,1) = 7.9288207377811359e-01;
  x(20,1) = 8.5461030487454659e-01;
  x(21,1) = 9.0737623107627052e-01;
  x(22,1) = 9.4932536598353467e-01;
  x(23,1) = 9.7916068012672586e-01;
  x(24,1) = 9.9602175739575660e-01;
  
  w(1,1) = 4.4181380823667880e-07;
  w(2,1) = 4.3891080586431201e-07;
  w(3,1) = 9.5395851507378659e-07;
  w(4,1) = 5.8239809472004843e-05;
  w(5,1) = 1.6344642635213010e-02;
  w(6,1) = 3.1296821887283180e-02;
  w(7,1) = 4.2124686175894800e-02;
  w(8,1) = 4.5051208977191913e-02;
  w(9,1) = 4.7690697800266843e-02;
  w(10,1) = 6.0385033827689512e-02;
  w(11,1) = 6.6953436726941803e-02;
  w(12,1) = 6.1632987128262373e-02;
  w(13,1) = 5.8777426243575133e-02;
  w(14,1) = 6.8000536377734400e-02;
  w(15,1) = 6.5169181035896473e-02;
  w(16,1) = 5.8537853759260752e-02;
  w(17,1) = 6.6393963256542510e-02;
  w(18,1) = 6.9487383240816963e-02;
  w(19,1) = 6.5388017033742682e-02;
  w(20,1) = 5.7615037516292503e-02;
  w(21,1) = 4.7613448595553103e-02;
  w(22,1) = 3.6070330972682661e-02;
  w(23,1) = 2.3456907208400709e-02;
  w(24,1) = 1.0195574027228540e-02;
    
elseif(d >= 1e-14)
    
  x(1,1) = 6.0259802828010197e-08;
  x(2,1) = 6.4112452629254725e-08;
  x(3,1) = 1.8628155294291291e-07;
  x(4,1) = 2.0291902089064219e-06;
  x(5,1) = 8.9028813070764993e-03;
  x(6,1) = 3.4200890351649117e-02;
  x(7,1) = 7.5086875259315941e-02;
  x(8,1) = 1.2958581230297750e-01;
  x(9,1) = 1.9504098151883351e-01;
  x(10,1) = 2.6797519678126042e-01;
  x(11,1) = 3.4285250621646890e-01;
  x(12,1) = 4.0809413694135482e-01;
  x(13,1) = 4.6466445119000088e-01;
  x(14,1) = 5.3280715172155013e-01;
  x(15,1) = 5.9785087496980005e-01;
  x(16,1) = 6.5212145233509644e-01;
  x(17,1) = 7.1349216706653362e-01;
  x(18,1) = 7.6793178964792841e-01;
  x(19,1) = 8.0297184872084026e-01;
  x(20,1) = 8.5511014358669346e-01;
  x(21,1) = 9.0673191020177668e-01;
  x(22,1) = 9.4877652132933721e-01;
  x(23,1) = 9.7889797965327363e-01;
  x(24,1) = 9.9596848386341985e-01;
  
  w(1,1) = 9.0793536164412342e-07;
  w(2,1) = -8.3903890427738055e-07;
  w(3,1) = 2.7824606774850160e-07;
  w(4,1) = 1.8211158813627250e-05;
  w(5,1) = 1.6958096506603210e-02;
  w(6,1) = 3.3363701460251451e-02;
  w(7,1) = 4.8078986817969710e-02;
  w(8,1) = 6.0476727232114787e-02;
  w(9,1) = 6.9867749061755344e-02;
  w(10,1) = 7.5156082331942875e-02;
  w(11,1) = 7.2642499040376105e-02;
  w(12,1) = 5.6725071684772609e-02;
  w(13,1) = 6.2203163645249637e-02;
  w(14,1) = 7.0323626522938054e-02;
  w(15,1) = 5.7427308047580138e-02;
  w(16,1) = 5.6440754545411517e-02;
  w(17,1) = 6.3186436661503906e-02;
  w(18,1) = 3.9459956104282282e-02;
  w(19,1) = 4.3242008847585271e-02;
  w(20,1) = 5.4782236956090968e-02;
  w(21,1) = 4.7408562508327722e-02;
  w(22,1) = 3.6333140635047508e-02;
  w(23,1) = 2.3727889170888208e-02;
  w(24,1) = 1.0330365886061449e-02;
   
else
    
    disp('Improper variable d selection')
    keyboard
    
end

% Set nodes and weights to their actual values

w = 2*x.*w;
x = x.^2;

% Flip ordering of nodes to work for singularity on left of panel

% x = x(end:-1:1);
% x = -x+1;
% w = w(end:-1:1);
% 
% % Convert quadrature rule to interval [a,b]
% 
% x = a + (b - a)*x;
% w = (b - a)*w;


%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
function C = LOCAL_construct_cont2(tt,flag_geom)

C             = zeros(6,length(tt));

if(strcmp(flag_geom,'pacman'))
C             = zeros(6,length(tt));
theta = 3*pi/2;
C(1,:)        = -     sign(2*pi*tt).*sin(1.5*2*pi*tt);
C(2,:)        = - 1.5*sign(2*pi*tt).*cos(1.5*2*pi*tt)*2*pi;
C(3,:)        =  2.25*sign(2*pi*tt).*sin(1.5*2*pi*tt)*(2*pi)^2;
C(4,:)        =     tan(theta/2)*sin(2*pi*tt);
C(5,:)        =     tan(theta/2)*cos(2*pi*tt)*2*pi;
C(6,:)        = -   tan(theta/2)*sin(2*pi*tt)*(2*pi)^2;
    
%   C(1,:)        = -     sign(-pi+2*pi*tt).*sin(1.5*(-pi+2*pi*tt));
%   C(2,:)        = -  1.5*sign(-pi+2*pi*tt).*cos(1.5*(-pi+2*pi*tt))*2*pi;
%   C(3,:)        =  2.25*sign(-pi+2*pi*tt).*sin(1.5*(-pi+2*pi*tt))*4*pi^2;
%   C(4,:)        =     tan(3*pi/4)*sin(-pi+2*pi*tt);
%   C(5,:)        =     tan(3*pi/4)*cos(-pi+2*pi*tt)*2*pi;
%   C(6,:)        = -   tan(3*pi/4)*sin(-pi+2*pi*tt)*4*pi^2;

elseif(strcmp(flag_geom,'tear'))

C             = zeros(6,length(tt));
C(1,:)        =      2*sign(2*pi*tt).*sin(2*pi*tt/2);
C(2,:)        =       2*pi*sign(2*pi*tt).*cos(2*pi*tt/2);
C(3,:)        = -(1/2)*(2*pi)^2*sign(2*pi*tt).*sin(2*pi*tt/2);
C(4,:)        = -tan(pi/4)*sin(2*pi*tt);
C(5,:)        = -2*pi*tan(pi/4)*cos(2*pi*tt);
C(6,:)        =  (2*pi)^2*tan(pi/4)*sin(2*pi*tt);

elseif(strcmp(flag_geom,'circ'))
C             = zeros(6,length(tt));
C(1,:)        =      cos(2*pi*tt);
C(2,:)        =      -2*pi*sin(2*pi*tt);
C(3,:)        = -4*pi^2*cos(2*pi*tt);
C(4,:)        = sin(2*pi*tt);
C(5,:)        = 2*pi*cos(2*pi*tt);
C(6,:)        =  -(2*pi)^2*sin(2*pi*tt);


elseif(strcmp(flag_geom,'star'))

C             = zeros(6,length(tt));
C(1,:)        = (1+0.3*cos(5*2*pi*tt)).*cos(2*pi*tt);
C(2,:)        = 2*pi*(-sin(2*pi*tt).*(0.3*cos(5*2*pi*tt)+1)-1.5*sin(5*2*pi*tt).*cos(2*pi*tt));
C(3,:)        =  (2*pi)^2*(3*sin(2*pi*tt).*sin(5*2*pi*tt)+cos(2*pi*tt).*(-7.8*cos(5*2*pi*tt)-1));
C(4,:)        =  sin(2*pi*tt).*(1+0.3*cos(5*2*pi*tt));
C(5,:)        =  2*pi*(-1.5*sin(2*pi*tt).*sin(5*2*pi*tt)+0.3*cos(5*2*pi*tt).*cos(2*pi*tt)+cos(2*pi*tt));
C(6,:)        = (2*pi)^2*(sin(2*pi*tt).*(-7.8*cos(5*2*pi*tt)-1)-3*sin(5*2*pi*tt).*cos(2*pi*tt));

elseif(strcmp(flag_geom,'box'))
% number of points per edge
% my geometry has 8 edges.
%     Npts = length(tt)/4;
len = 1.2;
C             = zeros(6,length(tt));

% make edge 1
ind = find(tt<1);
% ind = 1:Npts;
C(1,ind) = len*tt(ind);
C(2,ind) = len;
C(3,ind) = 0;
C(4,ind) = 0;
C(5,ind) = 0;
C(6,ind) = 0;
% make edge 2
ind = find(tt<2 & tt>1);
% ind = Npts+1:2*Npts;
C(1,ind) = len;
C(2,ind) = 0;
C(3,ind) = 0;
C(4,ind) = len*(tt(ind)-1);
C(5,ind) = len;
C(6,ind) = 0;

% make edge 3
% ind = 2*Npts+1:3*Npts;
ind = find(tt<3 & tt>2);
C(1,ind) = len*(1-(tt(ind)-2));
C(2,ind) = -len;
C(3,ind) = 0;
C(4,ind) = len;
C(5,ind) = 0;
C(6,ind) = 0;

% make edge 4
% ind = 3*Npts+1:4*Npts;
ind = find(tt<4 & tt>3);
C(1,ind) = 0;
C(2,ind) = 0;
C(3,ind) = 0;
C(4,ind) = len*(1-(tt(ind)-3));
C(5,ind) = -len;
C(6,ind) = 0;


elseif(strcmp(flag_geom,'Uright'))
% number of points per edge
% my geometry has 8 edges.
%     Npts = length(tt)/4;
len = 1;
C             = zeros(6,length(tt));

% make edge 1
ind = find(tt<1);
C(1,ind) = len*(tt(ind));
C(2,ind) = len;
C(3,ind) = 0;
C(4,ind) = 0;
C(5,ind) = 0;
C(6,ind) = 0;

%make edge2
ind = find(tt>1 & tt<2);
C(1,ind) = 1;
C(2,ind) = 0;
C(3,ind) = 0;
C(4,ind) = 0.25*len*(tt(ind)-1);
C(5,ind) = 0.25*len;
C(6,ind) = 0;

% make edge3
ind = find(tt>2 & tt<3);
C(1,ind) = -0.5*len*(tt(ind)-2)+1;
C(2,ind) = -0.5*len;
C(3,ind) = 0;
C(4,ind) = 0.25;
C(5,ind) = 0;
C(6,ind) = 0;

% make edge 4
ind = find(tt>3 & tt<4);
C(1,ind) = 0.5;
C(2,ind) = 0;
C(3,ind) = 0;
C(4,ind) = 0.5*len*(tt(ind)-3)+0.25;
C(5,ind) = 0.5*len;
C(6,ind) = 0;

% make edge 5
ind = find(tt>4 & tt<5);
C(1,ind) = 0.5*len*(tt(ind)-4)+0.5;
C(2,ind) = 0.5*len;
C(3,ind) = 0;
C(4,ind) = 0.75;
C(5,ind) = 0;
C(6,ind) = 0;
 
% make edge 6
ind = find(tt>5 & tt<6);
C(1,ind) = 1;
C(2,ind) = 0;
C(3,ind) = 0;
C(4,ind) = 0.25*(tt(ind)-5)+0.75;
C(5,ind) = 0.25;
C(6,ind) = 0;

% make edge 7
ind = find(tt>6 & tt<7);
C(1,ind) = -1*(tt(ind)-6)+1;
C(2,ind) = -1;
C(3,ind) = 0;
C(4,ind) = 1;
C(5,ind) = 0;
C(6,ind) = 0;

% make edge 8
ind = find(tt>7 & tt<8);
C(1,ind) = 0;
C(2,ind) = 0;
C(3,ind) = 0;
C(4,ind) = -1*(tt(ind)-7)+1;
C(5,ind) = -1;
C(6,ind) = 0;

else
  fprintf(1,'This option for the geometry is not implemented.\n');
  keyboard

end

return

