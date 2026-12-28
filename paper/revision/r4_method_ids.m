function methods = r4_method_ids()
%R4_METHOD_IDS 23 configurations with one representative of classical HC.
% HC-N-BF is the only default HC run: HC does not depend on N/E/R or BF/AF.
% Historical HC IDs remain accepted by r4_method_spec, but are not repeated
% in the main comparison. All default Halpern IDs explicitly include N/E/R,
% using FAMILY-MODIFICATION-HISTORY, e.g. HFA-N-BF or HFA-E-BF.
methods={'AHALS','HER','HC-N-BF','HA-N-BF','HA-N-AF', ...
    'HFA-N-BF','HFA-N-AF','HFB-N-BF','HFB-N-AF','L-BFGS-B','GN'};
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
