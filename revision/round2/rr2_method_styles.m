function [styles,specs] = rr2_method_styles(methods,legacy_history)
%RR2_METHOD_STYLES Stable print styles for twelve methods and legacy aliases.
% Family determines color; BF/AF use distinct line and marker styles.
if nargin<2, legacy_history='BF'; end
methods=reshape(cellstr(string(methods)),1,[]);
template=struct('color',[0,0,0],'fill_color',[0,0,0],'line_style','-','marker','o','label','');
styles=repmat(template,1,numel(methods)); specs=struct([]);
for k=1:numel(methods)
    spec=r4_method_spec(methods{k},legacy_history); specs(k)=spec; %#ok<AGROW>
    base=r4_method_style(methods{k},legacy_history);
    styles(k).color=base.color; styles(k).line_style=base.line_style;
    styles(k).label=spec.display_id;
    switch spec.family
        case 'AHALS', styles(k).marker='+';
        case 'HER', styles(k).marker='x';
        case 'L-BFGS-B', styles(k).marker='d';
        case 'GN', styles(k).marker='^';
    end
    if spec.is_halpern
        if strcmp(spec.history,'BF')
            styles(k).line_style='-'; styles(k).marker='o';
        else
            styles(k).line_style='--'; styles(k).marker='s';
        end
    end
    styles(k).fill_color=styles(k).color;
    if strcmp(spec.history,'AF'), styles(k).fill_color=0.55*styles(k).color+0.45; end
end
end
