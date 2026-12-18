function plot_operator_disconnection()
sizes=[10 100 1000];
rounds=zeros(numel(sizes),3);
for k=1:numel(sizes)
    data=validate_operator_disconnection(sizes(k));
    rounds(k,:)=data.Rounds.';
end
f=figure('Visible','off','Color','white','Position',[100 100 930 490]);
f.Theme='light';
bars=bar(1:3,rounds,'grouped');
xticks(1:3); xticklabels({'10','100','1,000'}); xlabel('Operators'); ylabel('Consensus rounds');
title('Consensus after peer links change at round 20');
legend({'Peer ring intact','Peer ring split into two chains','Utility links only'},'Location','southoutside','Orientation','horizontal');
ylim([0 325]); grid on
for k=1:numel(bars)
    text(bars(k).XEndPoints,bars(k).YEndPoints,string(rounds(:,k)), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom');
end
set(gca,'Color','white','XColor','black','YColor','black');
set(findall(f,'Type','legend'),'Color','white','TextColor','black');
folder=fileparts(fileparts(mfilename('fullpath')));
exportgraphics(f,fullfile(folder,'figures','operator_disconnection_by_size.png'),'Resolution',220,'BackgroundColor','white');
close(f);
end
