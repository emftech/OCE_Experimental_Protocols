%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Author: Estéfano Machado Ferrer
% Date of creation: 17-12-2026
%
% Reads the digitized median stress-strain curves of the PC (Ecoflex) phantom
% out of Theory_MechanicalTests_SmallStrainModulus.fig, saves them as CSV and
% prints the tangent modulus for several fit ranges.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
D=[jbo_paths('data') '/SD-OCT-1310nm/Manuscript_JBO_Inputs/PC_Phantom_Mechanical'];
f=openfig(fullfile(D,'Theory_MechanicalTests_SmallStrainModulus.fig'),'invisible'); ax=findobj(f,'Type','axes');
for a=ax(:).'
    t=string(a.Title.String); n="Compression"; if contains(t,"Traction"), n="Traction"; end
    l=findobj(a,'Type','line'); [~,i]=max(arrayfun(@(q) numel(q.XData),l)); x=l(i).XData(:); y=l(i).YData(:);
    writetable(table(x,y,'VariableNames',{'EngStrain','NominalStress_MPa'}),fullfile(D,"Digitized_Median_"+n+".csv"));
    fprintf('%s: %d points, strain %.4f-%.3f\n',n,numel(x),x(1),x(end));
    for r=[.02 .05 .1 .2], k=x<=r; p=polyfit(x(k),y(k),1); fprintf('  0-%g %%: E = %.3f MPa (line), %.3f (through origin), n %d\n',100*r,p(1),x(k)\y(k),nnz(k)); end
end
