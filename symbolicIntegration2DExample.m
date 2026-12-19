%[text] **Example:** Integration over the rectangle $R = \[x\_{1}, x\_{2}\]\\times \[y\_{1}, y\_{2}\]$ of the function $f(x,y) = x + y$ as an iterate integral,
%[text]{"align":"center"} $I =  \\int\_{x\_{1}}^{x\_{2}}\\mathrm{d} x\\int\_{y\_{1}}^{y\_{2}} f(x,y)\\,\\mathrm{d}y =  \\int\_{x\_{1}}^{x\_{2}}\\mathrm{d} x\\int\_{y\_{1}}^{y\_{2}} \\left(x + y\\right)\\,\\mathrm{d}y.$
clearvars
close all
syms x y
%Integration over a rectangle
G = @(x,y) x+y;
G(3,4) %[output:0353a618]
doubleIntegral = int(int(G(x,y),x,0,1),y,0,2);
fprintf("Value of he double integral I = %s", doubleIntegral) %[output:86311303]

%[appendix]{"version":"1.0"}
%---
%[metadata:view]
%   data: {"layout":"inline"}
%---
%[output:0353a618]
%   data: {"dataType":"textualVariable","outputData":{"name":"ans","value":"7"}}
%---
%[output:86311303]
%   data: {"dataType":"text","outputData":{"text":"Value of he double integral I = 3","truncated":false}}
%---
