function robot_arm_project
clc; clear; close all;
if ~exist('results','dir'), mkdir('results'); end

%% 参数定义（可替换为真实型号）
robot.g = 9.81;

% 连杆参数
robot.link(1).L = 0.35; robot.link(1).m = 3.2; robot.link(1).Izz = 0.045; robot.link(1).qmin = deg2rad(-170); robot.link(1).qmax = deg2rad(170);
robot.link(2).L = 0.30; robot.link(2).m = 2.4; robot.link(2).Izz = 0.030; robot.link(2).qmin = deg2rad(-120); robot.link(2).qmax = deg2rad(120);
robot.link(3).L = 0.20; robot.link(3).m = 1.6; robot.link(3).Izz = 0.012; robot.link(3).qmin = deg2rad(-170); robot.link(3).qmax = deg2rad(170);

% 电机参数
robot.motor(1).Tr = 0.64; robot.motor(1).Tp = 1.90; robot.motor(1).rpm = 3000; robot.motor(1).ratio = 100;
robot.motor(2).Tr = 0.48; robot.motor(2).Tp = 1.40; robot.motor(2).rpm = 3000; robot.motor(2).ratio = 100;
robot.motor(3).Tr = 0.32; robot.motor(3).Tp = 0.95; robot.motor(3).rpm = 3000; robot.motor(3).ratio = 80;

%% 1) 工作空间
N = 2e4;
Q = zeros(N,3); XY = zeros(N,2);
for i = 1:N
    for j = 1:3
        Q(i,j) = robot.link(j).qmin + rand*(robot.link(j).qmax-robot.link(j).qmin);
    end
    T = fkine3R(Q(i,:),robot);
    XY(i,:) = T(1:2);
end
figure('Color','w'); scatter(XY(:,1),XY(:,2),4,'.'); axis equal; grid on;
title('3R机械臂工作空间'); xlabel('x (m)'); ylabel('y (m)');
saveas(gcf,'results/workspace.png');

%% 2) 五点路径 + LSPB
pts = [ 0.55  0.05;
        0.45  0.30;
        0.20  0.40;
        0.10  0.15;
        0.35 -0.10];

phi = 0; % 末端姿态
dt = 0.005;
segmentT = 1.5;
blendT = 0.25;
[pathXY, tvec] = multiSegmentLSPB(pts,segmentT,blendT,dt);

% 逆解得到期望关节轨迹
qd = zeros(length(tvec),3);
for k = 1:length(tvec)
    qd(k,:) = ikine3R(pathXY(k,1),pathXY(k,2),phi,robot);
end
qd_dot = [zeros(1,3); diff(qd)/dt];
qd_ddot = [zeros(1,3); diff(qd_dot)/dt];

%% 3) 动力学 + PD跟踪
Kp = diag([140 120 80]);
Kd = diag([20 18 12]);
q = qd(1,:) + deg2rad([5 -4 3]);
qdot = [0 0 0];

q_hist = zeros(size(qd)); qdot_hist = q_hist; qddot_hist = q_hist;
tau_hist = q_hist; ee_v = zeros(length(tvec),2); ee_a = ee_v;

for k = 1:length(tvec)
    e = qd(k,:) - q;
    ed = qd_dot(k,:) - qdot;

    M = massMatrix3R(q,robot);
    Cqdot = coriolisTerm3R(q,qdot,robot);
    G = gravityTerm3R(q,robot);

    tau = (Kp*e.' + Kd*ed.' + G.').';
    qddot = (M \ (tau.' - Cqdot.' - G.')).';

    qdot = qdot + qddot*dt;
    q = q + qdot*dt;

    q_hist(k,:) = q; qdot_hist(k,:) = qdot; qddot_hist(k,:) = qddot; tau_hist(k,:) = tau;

    J = jacobian3R(q,robot);
    ee_v(k,:) = (J*qdot.').';
    if k>1, ee_a(k,:) = (ee_v(k,:)-ee_v(k-1,:))/dt; end
end

%% 图：轨迹跟踪
ee_d = zeros(length(tvec),2); ee_r = ee_d;
for k=1:length(tvec)
   ee_d(k,:) = fkine3R(qd(k,:),robot);
   ee_r(k,:) = fkine3R(q_hist(k,:),robot);
end
figure('Color','w'); hold on; grid on; axis equal;
plot(ee_d(:,1),ee_d(:,2),'r--','LineWidth',1.5);
plot(ee_r(:,1),ee_r(:,2),'b-','LineWidth',1.2);
plot(pts(:,1),pts(:,2),'ko','MarkerFaceColor','y');
legend('期望轨迹','实际轨迹','5个路径点');
title('末端路径跟踪（LSPB + PD）'); xlabel('x(m)'); ylabel('y(m)');
saveas(gcf,'results/path_tracking.png');

%% 图：关节运动学
figure('Color','w');
subplot(3,1,1); plot(tvec,qdot_hist); grid on; title('关节角速度'); ylabel('rad/s');
subplot(3,1,2); plot(tvec,qddot_hist); grid on; title('关节角加速度'); ylabel('rad/s^2');
subplot(3,1,3); plot(tvec,tau_hist); grid on; title('关节驱动力矩'); ylabel('N·m'); xlabel('s');
saveas(gcf,'results/joint_kinematics.png');

%% 图：末端速度加速度
speed = sqrt(sum(ee_v.^2,2)); acc = sqrt(sum(ee_a.^2,2));
figure('Color','w');
subplot(2,1,1); plot(tvec,speed,'LineWidth',1.3); grid on; ylabel('m/s'); title('末端速度');
subplot(2,1,2); plot(tvec,acc,'LineWidth',1.3); grid on; ylabel('m/s^2'); xlabel('s'); title('末端加速度');
saveas(gcf,'results/ee_kinematics.png');

fprintf('Max joint speed [rad/s]: %s\n', mat2str(max(abs(qdot_hist),[],1),4));
fprintf('Max joint acc   [rad/s^2]: %s\n', mat2str(max(abs(qddot_hist),[],1),4));
fprintf('Max EE speed [m/s]: %.4f\n', max(speed));
fprintf('Max EE acc   [m/s^2]: %.4f\n', max(acc));
end

function p = fkine3R(q,robot)
L1=robot.link(1).L; L2=robot.link(2).L; L3=robot.link(3).L;
t1=q(1); t2=q(2); t3=q(3);
p = [L1*cos(t1)+L2*cos(t1+t2)+L3*cos(t1+t2+t3), ...
     L1*sin(t1)+L2*sin(t1+t2)+L3*sin(t1+t2+t3)];
end

function J = jacobian3R(q,robot)
L1=robot.link(1).L; L2=robot.link(2).L; L3=robot.link(3).L;
t1=q(1); t2=q(2); t3=q(3);
s1=sin(t1); c1=cos(t1); s12=sin(t1+t2); c12=cos(t1+t2); s123=sin(t1+t2+t3); c123=cos(t1+t2+t3);
J = [-L1*s1-L2*s12-L3*s123, -L2*s12-L3*s123, -L3*s123;
      L1*c1+L2*c12+L3*c123,  L2*c12+L3*c123,  L3*c123];
end

function q = ikine3R(x,y,phi,robot)
L1=robot.link(1).L; L2=robot.link(2).L; L3=robot.link(3).L;
wx = x - L3*cos(phi); wy = y - L3*sin(phi);
D = (wx^2+wy^2-L1^2-L2^2)/(2*L1*L2); D=max(min(D,1),-1);
q2 = atan2(sqrt(1-D^2),D); % 肘下/肘上可切换
q1 = atan2(wy,wx)-atan2(L2*sin(q2),L1+L2*cos(q2));
q3 = phi-q1-q2;
q = [q1 q2 q3];
end

function M = massMatrix3R(q,robot)
n=3; M=zeros(n);
for i=1:n
    Jv = comJacobian(q,robot,i);
    Jw = [ones(1,i), zeros(1,n-i)];
    M = M + robot.link(i).m*(Jv.'*Jv) + robot.link(i).Izz*(Jw.'*Jw);
end
end

function Cqdot = coriolisTerm3R(q,qdot,robot)
n=3; C=zeros(n);
eps=1e-6;
M0 = massMatrix3R(q,robot);
for i=1:n
    dq = zeros(1,n); dq(i)=eps;
    dM{i} = (massMatrix3R(q+dq,robot)-M0)/eps;
end
for k=1:n
 for j=1:n
  s=0;
  for i=1:n
   c = 0.5*(dM{i}(k,j)+dM{j}(k,i)-dM{k}(i,j));
   s = s + c*qdot(i);
  end
  C(k,j)=s;
 end
end
Cqdot = (C*qdot.').';
end

function G = gravityTerm3R(q,robot)
n=3; eps=1e-6; U0 = potential(q,robot); G=zeros(1,n);
for i=1:n
   dq=zeros(1,n); dq(i)=eps;
   G(i)=(potential(q+dq,robot)-U0)/eps;
end
end

function U = potential(q,robot)
U=0;
for i=1:3
    pc = comPos(q,robot,i);
    U = U + robot.link(i).m*robot.g*pc(2);
end
end

function Jv = comJacobian(q,robot,idx)
n=3; Jv=zeros(2,n);
for k=1:n
    if k<=idx
        Jv(:,k) = dcom_dqk(q,robot,idx,k).';
    end
end
end

function d = dcom_dqk(q,robot,idx,k)
eps=1e-7; dq=zeros(1,3); dq(k)=eps;
p1=comPos(q+dq,robot,idx); p0=comPos(q,robot,idx); d=(p1-p0)/eps;
end

function p = comPos(q,robot,idx)
L=[robot.link.L];
theta=cumsum(q);
x=0; y=0;
for i=1:idx-1
   x=x+L(i)*cos(theta(i)); y=y+L(i)*sin(theta(i));
end
x=x+0.5*L(idx)*cos(theta(idx)); y=y+0.5*L(idx)*sin(theta(idx));
p=[x y];
end

function [path,t] = multiSegmentLSPB(pts,Tf,Tb,dt)
path=[]; t=[]; t0=0;
for i=1:size(pts,1)-1
    p0=pts(i,:); p1=pts(i+1,:);
    [s,tt]=lspb(0,1,Tf,Tb,dt);
    seg = p0 + (p1-p0).*s(:);
    path=[path; seg]; %#ok<AGROW>
    t=[t; t0+tt(:)]; %#ok<AGROW>
    t0=t(end)+dt;
end
end

function [s,t] = lspb(q0,q1,Tf,Tb,dt)
t=(0:dt:Tf).';
V=(q1-q0)/(Tf-Tb);
a=V/Tb;
s=zeros(size(t));
for k=1:length(t)
    tk=t(k);
    if tk<=Tb
        s(k)=q0+0.5*a*tk^2;
    elseif tk<=Tf-Tb
        s(k)=q0+V*(tk-Tb/2);
    else
        td=Tf-tk;
        s(k)=q1-0.5*a*td^2;
    end
end
end
