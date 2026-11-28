function Table(t)
  local widths = {
    [2] = {0.32, 0.68},
    [3] = {0.30, 0.34, 0.36},
    [4] = {0.37, 0.21, 0.21, 0.21}
  }
  local n = #t.colspecs
  for i,spec in ipairs(t.colspecs) do
    t.colspecs[i] = {spec[1], widths[n] and widths[n][i] or 1/n}
  end
  return t
end
-- Permit line breaks at punctuation in long inline identifiers in narrow cells.
function Code(el)
  if FORMAT == "latex" and el.text:match("^[%w_./%-]+$") then
    local s = el.text:gsub("_", "\\_\\allowbreak{}"):gsub("/", "/\\allowbreak{}")
    s = s:gsub("%.", ".\\allowbreak{}"):gsub("(%l)(%u)", "%1\\allowbreak{}%2")
    if el.text:match("^%x+$") and #el.text >= 20 then
      s = s:gsub("(%x%x%x%x%x%x%x%x)", "%1\\allowbreak{}")
    end
    return pandoc.RawInline("latex", "\\texttt{" .. s .. "}")
  end
  if FORMAT == "latex" and (el.text:find("{", 1, true) or el.text:match("^%[")) then
    -- Let Pandoc escape JSON and section names before introducing line breaks.
    local doc = pandoc.Pandoc({pandoc.Plain({el})})
    local tex = pandoc.write(doc, "latex"):gsub("%s+$", "")
    tex = tex:gsub("([,:])", "%1\\allowbreak{}"):gsub("\\_", "\\_\\allowbreak{}")
    return pandoc.RawInline("latex", tex)
  end
end
