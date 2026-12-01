function methods = r4_method_ids()
%R4_METHOD_IDS 28 labels: four baselines and 4x3x2 Halpern settings.
% The original twelve IDs retain their spelling and ordering; an omitted
% modification means N. E/R use FAMILY-E/R-HISTORY, e.g. HFA-E-BF.
% All six HC labels have identical mathematical iterates when their other
% settings match. They are retained as declared controls, not six algorithms.
methods={'AHALS','HER','HC-BF','HC-AF','HA-BF','HA-AF', ...
    'HFA-BF','HFA-AF','HFB-BF','HFB-AF','L-BFGS-B','GN'};
families={'HC','HA','HFA','HFB'};
modifications={'E','R'}; histories={'BF','AF'};
for k=1:numel(families)
    for m=1:numel(modifications)
        for h=1:numel(histories)
            methods{end+1}=[families{k},'-',modifications{m},'-',histories{h}]; %#ok<AGROW>
        end
    end
end
end
