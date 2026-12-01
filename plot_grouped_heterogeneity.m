clear
clc
close all

%% Load results

file=fullfile('heterogeneity_sweep_n10000','grouped_heterogeneity_results.mat');
D=load(file,'results');
results=D.results;

n_cases=numel(results);
n=numel(results(1).E_single);

E=zeros(n,n_cases);
B=zeros(n,n_cases);

for k=1:n_cases
    E(:,k)=results(k).E_single(:);
    B(:,k)=results(k).B_split(:);
end

%% Figure

figure(1)
clf
set(gcf,'Color','w','Position',[100 50 1100 700])
tiledlayout(2,1,'Padding','normal','TileSpacing','compact');

data_all={E,B};
x_labels={'Single-dose efficacy, $E_{\%}$ (\%)','Split-dose benefit, $B_{\%}$ (\%)'};
panel_labels={'$\mathrm{(a)}$','$\mathrm{(b)}$'};

colours=[0.48 0.49 0.53;
         0.52 0.68 0.83;
         0.50 0.74 0.65;
         0.84 0.65 0.70;
         0.68 0.63 0.83];

case_labels={'$\begin{array}{r}\mathrm{Physiology}\\+~\mathrm{exposure}\end{array}$',...
             '$\mathrm{Kinetics}$','$\mathrm{Exposure}$','$\mathrm{Physiology}$','$\mathrm{Full}$'};

for p=1:2
    ax=nexttile;
    hold(ax,'on')

    data=data_all{p};
    Q=prctile(data,[5 25 50 75 95],1);
    ypos=n_cases:-1:1;

    for k=1:n_cases
        y=ypos(k);
        q=Q(:,k);
        c=colours(k,:);
        edge=0.73*c;

        plot(ax,[q(1) q(5)],[y y],'-','Color',edge,'LineWidth',2);
        plot(ax,[q(2) q(4)],[y y],'-','Color',c,'LineWidth',9);
        plot(ax,q(3),y,'o','MarkerSize',9,'MarkerFaceColor','w','MarkerEdgeColor',edge,'LineWidth',2);
        plot(ax,[q(1) q(1)],[y-0.075 y+0.075],'-','Color',edge,'LineWidth',2);
        plot(ax,[q(5) q(5)],[y-0.075 y+0.075],'-','Color',edge,'LineWidth',2);
    end

    ylim(ax,[0.5 n_cases+0.5])
    xmin=5*floor((min(Q(1,:))-2)/5);
    xmax=5*ceil((max(Q(5,:))+2)/5);
    xlim(ax,[xmin xmax])

    yticks(ax,1:n_cases)
    yticklabels(ax,case_labels)

    set(ax,'FontSize',19,'TickLabelInterpreter','latex','LineWidth',1.2);
    xlabel(ax,x_labels{p},'Interpreter','latex','FontSize',24);
    text(ax,0.98,0.93,panel_labels{p},'Units','normalized','HorizontalAlignment','right','VerticalAlignment','top','Interpreter','latex','FontSize',24);

    grid(ax,'off')
    box(ax,'on')
end

%% Save figures

outdir=fileparts(file);
drawnow

savefig(gcf,fullfile(outdir,'grouped_heterogeneity_quantile_latex.fig'));
exportgraphics(gcf,fullfile(outdir,'grouped_heterogeneity_quantile_latex.png'),'Resolution',300);
exportgraphics(gcf,fullfile(outdir,'grouped_heterogeneity_quantile_latex.pdf'),'ContentType','vector');