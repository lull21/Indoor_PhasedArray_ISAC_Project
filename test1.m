 
% 切比雪夫加权天线阵列方向图仿真
N = 16; % 阵元数
d = 0.5; % 阵元间距（单位：波长）
sll = -30; % 期望的旁瓣电平（dB）
 
% 生成切比雪夫加权系数
w = chebwin(N, sll);
 
% 计算方向图
theta = -90:0.1:90;
AF = zeros(size(theta));
for n = 0:N-1
    AF = AF + w(n+1)*exp(1j*2*pi*d*n*sind(theta));
end
 
% 绘图
plot(theta, 20*log10(abs(AF)/max(abs(AF))));
grid on;
xlabel('角度 (度)');
ylabel('归一化增益 (dB)');
title('切比雪夫加权天线阵列方向图');