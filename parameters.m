clc
clear all
close all
%%
Ts = 0.001;
% Model Parameters
lo = 0.330; % m % from pivot to rod
m1o = 0.103; % kg
mw1 = 0.110; % kg
m1 = m1o + mw1;    % kg
m2o = 0.785; % kg
mw2 = 0.5 * 1; % kg
m2 = m2o + mw2;    %kg
lco = 0.071; % m % cg without weights and rod
Jo_st = 0.0246 % kg.m^2
t = 14e-3; % m % plate thickness
lt = 7e-2; % m % from plate to weight top
lb = lt + 31e-3 * 1; % m % from plate to weight bottom
lw2 = -(t+lt+lb)/2; % m pivot to cg of weights
lc = (mw2*lw2 + m2o*lco)/m2; % -0.0295; %m
g=9.81; %m/s^2
Jo = Jo_st + m1 * lo^2 + mw2 * lw2^2 % 0.0595 ;% [kg-m^2]
J_st = Jo - m1 * lo^2;

% m2_st = J / lo^2;
% m_st = m1 * m2_st / (m1 + m2_st);

kx = 50200; % pulse/m
kpm = 1/kx; % pulse to meters
ka = 2546; % pulse / rad
kpr = 1/ka; % pulse to radian
%Linearize the system about x=0, theta =0
% output y:= theta, input u =F(t) and the state variables,
% X:=[ theta ,theta_dot, x,x_dot]
A=[0 1 0 0;m2*lc*g/J_st 0 m1*g/J_st 0; 0 0 0 1; (J_st-m2*lo*lc)*g/J_st 0 -m1*lo*g/J_st 0]
B=[0;-lo/J_st;0;Jo/(m1*J_st)]
C=[1 0 0 0]

% volt =0.3, a=107880; F=ma, 
a=2.1490; % 107880;
F=m1*a;
v=0.3;
kfv= (v/F);

%% PD Controller for the sliding rod

fn = 2; % Hz
wn = 2*pi*fn;
% wn = 10;
zeta1 = 0.9;
zeta2 = 0.99;


p1 = -zeta1 * wn + j * wn*sqrt(1-zeta1^2);
p2 = conj(p1);
p3 = -zeta2 * wn + j * wn*sqrt(1-zeta2^2);
p4 = conj(p3);
P = [p1 p2 p3 p4];


k = place(A,B,P)
%% Extended System

Ae = [A zeros(4,1); -C 0];
Be = [B;0];
Pe = [P -60];
Ke = place(Ae,Be,Pe);

%% LQR
Q = diag([100 1 100 1 1000]);
R = 1;
[Ke,S,E] = lqr(Ae,Be,Q,R);
%
k = Ke(1:4)
ki = -Ke(5)
%% LQR
% Q= C1'*C1
% R=1;
% 
% k= lqr(A,B,Q,R)
% ki=0;

%% Observer
C1 = [1 0 0 0; 0 0 1 0];
L = place(A',C1',10*E(1:4))'