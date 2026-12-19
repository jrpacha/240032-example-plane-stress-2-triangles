clearvars
close all

square = [0, 0;
    120, 0;
    120, 160;
    0, 160;
    0, 0];

plot(square(:,1),square(:,2),'-','LineWidth',2,'Color','black')
xlim([-1,125]);
ylim([-10,170]);
axis equal
axis off
hold on

text(-1,-10,'$1$','FontSize',30,'Interpreter','latex')
text(119,-10,'$2$','FontSize',30,'Interpreter','latex')
text(119,169,'$3$','FontSize',30,'Interpreter','latex')
text(-1,169,'$4$','FontSize',30,'Interpreter','latex')

text(54,80,'$\Omega$','FontSize',55,'Interpreter','latex')
text(40,-25,'Figure $2$','Fontsize',30,'Interpreter','latex')

hold off

saveas(gcf,'figure3.png')