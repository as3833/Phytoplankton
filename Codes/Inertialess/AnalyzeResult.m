clear;clc;close all;
% polyconc000XXXX.dat consists of 18 columns: 
% time,r,xcoord,zcoord,zcoord,poly_conc_sing_,&
% u_vel,v_vel,w_vel,&
% dudx,dudy,dudz,&
% dvdx,dvdy,dvdz,&
% dwdx,dwdy,dwdz

% We choose a plane going through y=0
% We care about u_vel and w_vel and their gradients along x and z

% Plot particle speed vs time
load('OrientationandAngular.dat')

Time=OrientationandAngular(:,1);
VerticalVel=OrientationandAngular(:,end);

figure,plot(Time,VerticalVel,'LineWidth',2)
xlabel('Time')
ylabel('Vertical particle speed (downward)')
set(gca,'FontSize',30,'TickLabelInterpreter','latex');

% Plot concentration and velocity fields at a given snapshot

FieldData=load('polyconc0000200.dat');


Ts=unique(FieldData(:,1));
[~,Ts_np]= min(abs(Ts-Time));

timesnap=Time(Ts_np);
xcoord=FieldData(:,3);
zcoord=-1*FieldData(:,5);
polyconc=FieldData(:,6);

u_vel=FieldData(:,7);
w_vel=FieldData(:,9)+VerticalVel(Ts_np);

dudx=FieldData(:,10);
dudy=FieldData(:,11);
dudz=FieldData(:,12);
dvdx=FieldData(:,13);
dvdy=FieldData(:,14);
dvdz=FieldData(:,15);
dwdx=FieldData(:,16);
dwdy=FieldData(:,17);
dwdz=FieldData(:,18);

% ======================== Polymer Concentration ========================
figure,scatter(xcoord,zcoord,100,polyconc,'.')
xlim([-5 5])
ylim([-5 5])
colormap( bluewhitered(500))
set(gca,'FontSize',30,'TickLabelInterpreter','latex');
clim([0 0.2])
colorbar
title(['Concentration at t=',num2str(timesnap)])

% ======================== Velocity ========================
figure,scatter(xcoord,zcoord,100,u_vel,'.')
xlim([-5 5])
ylim([-5 5])
colormap( bluewhitered(500))
set(gca,'FontSize',30,'TickLabelInterpreter','latex');
title('Horizontal velocity')

figure,scatter(xcoord,zcoord,100,w_vel,'.')
xlim([-5 5])
ylim([-5 5])
colormap( bluewhitered(500))
set(gca,'FontSize',30,'TickLabelInterpreter','latex');
title('Vertical relative velocity of fluid')

figure,scatter(xcoord,zcoord,100,sqrt(u_vel.^2+w_vel.^2),'.')
xlim([-5 5])
ylim([-5 5])
colormap( bluewhitered(500))
set(gca,'FontSize',30,'TickLabelInterpreter','latex');
title('Speed')

% ======================== Velocity Gradients ========================
figure,scatter(xcoord,zcoord,100,dudx,'.')
xlim([-5 5])
ylim([-5 5])
colormap( bluewhitered(500))
set(gca,'FontSize',30,'TickLabelInterpreter','latex');
title('dudx')

figure,scatter(xcoord,zcoord,100,dudz,'.')
xlim([-5 5])
ylim([-5 5])
colormap( bluewhitered(500))
set(gca,'FontSize',30,'TickLabelInterpreter','latex');
title('dudz')

figure,scatter(xcoord,zcoord,100,dwdx,'.')
xlim([-5 5])
ylim([-5 5])
colormap( bluewhitered(500))
set(gca,'FontSize',30,'TickLabelInterpreter','latex');
title('dwdx')

figure,scatter(xcoord,zcoord,100,dwdz,'.')
xlim([-5 5])
ylim([-5 5])
colormap( bluewhitered(500))
set(gca,'FontSize',30,'TickLabelInterpreter','latex');
title('dwdz')
