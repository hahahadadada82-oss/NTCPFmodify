function methods = r4_method_ids()
%R4_METHOD_IDS 23 configurations with one representative of classical HC.
% HC-BF is the only default HC run: HC does not depend on N/E/R or BF/AF.
% Historical HC IDs remain accepted by r4_method_spec, but are not repeated
% in the main comparison. An omitted modification means N; E/R use
% FAMILY-E/R-HISTORY, e.g. HFA-E-BF.
methods={'AHALS','HER','HC-BF','HA-BF','HA-AF', ...
    'HFA-BF','HFA-AF','HFB-BF','HFB-AF','L-BFGS-B','GN'};
families={'HA','HFA','HFB'};
modifications={'E','R'}; histories={'BF','AF'};
for k=1:numel(families)
    for m=1:numel(modifications)
        for h=1:numel(histories)
            methods{end+1}=[families{k},'-',modifications{m},'-',histories{h}]; %#ok<AGROW>
        end
    end
end
end
