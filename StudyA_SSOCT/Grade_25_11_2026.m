function g = Grade_25_11_2026(ExpName)
% Grade folder of a 25-11-2026 acquisition, exactly as in Table 3.1 of the
% LaTeX report (Reports/LaTeX_Report_25_11_2026): Q1 accepted, Q2 caveats,
% Q3 not usable for speed, Not processed. Data/ and Results/ are sorted into
% these subfolders, so scripts build paths as fullfile(Dir, Grade(name), name).
% ExpName may be the short tag ('285us_16_r1') or the full file name.
tok = regexp(ExpName, '(\d+)us_.*?(?:OCE_)?(\d+)_(?:30_12_12_)?r(\d+)', 'tokens', 'once');
if isempty(tok), tok = regexp(ExpName, '(\d+)us_(\d+)_r(\d+)', 'tokens', 'once'); end
t = sprintf('%sus_%s_r%s', tok{:});
Q3 = {'285us_2_r1','285us_2_r2','220us_2_r1','240us_8_r1','240us_8_r2','240us_8_r3'};
NP = {'285us_8_r1','285us_8_r2','285us_8_r3','220us_32_r1'};
Q2 = {'220us_8_r3','285us_4_r1','285us_4_r2','285us_4_r3','220us_4_r1','220us_4_r2'};
p = str2double(tok{1});
if ismember(t, NP),      g = 'Not_Processed';
elseif ismember(t, Q3),  g = 'Q3_Not_Usable_for_Speed';
elseif ismember(t, Q2) || p == 500, g = 'Q2_Caveats';
else,                    g = 'Q1_Accepted';
end
end
