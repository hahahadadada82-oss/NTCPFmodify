function [styles,specs] = rr2_method_styles(methods,legacy_history)
%RR2_METHOD_STYLES Stable styles for 23 default settings and legacy aliases.
% Family sets hue, N/E/R sets marker/tone, BF/AF sets line/fill style.
if nargin<2, legacy_history='BF'; end
methods=reshape(cellstr(string(methods)),1,[]);
template=struct('color',[0,0,0],'fill_color',[0,0,0],'line_style','-','marker','o','label','');
styles=repmat(template,1,numel(methods)); specs=struct([]);
for k=1:numel(methods)
    spec=r4_method_spec(methods{k},legacy_history); specs(k)=spec; %#ok<AGROW>
    base=r4_method_style(methods{k},legacy_history);
    styles(k).color=base.color; styles(k).line_style=base.line_style;
    styles(k).marker=base.marker; styles(k).fill_color=base.fill_color;
    styles(k).label=spec.display_id;
end
end
