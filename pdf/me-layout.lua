-- Molecular Ecology submission layout (PDF output only).
--
--  * title page, abstract and main text each start on a new page
--  * References, Tables and Figures start on a new page
--  * references get a 0.5in hanging indent
--  * in Tables and Figures, each table / figure (with its legend)
--    sits on its own page
--  * line numbers are switched off from the References onward, and
--    Tables and Figures are single spaced
--  * `runningtitle` metadata, if present, sets \runningtitle for the header

local newpage = {
  Abstract = true, Introduction = true, References = true,
  Tables = true, Figures = true,
}

local function latex(s) return pandoc.RawBlock('latex', s) end

function Pandoc(doc)
  local out = {}
  local section = nil      -- current level-1 heading text
  local in_refs = false
  local first_item = true  -- first table/figure after a heading

  for _, b in ipairs(doc.blocks) do
    if b.t == 'Header' and b.level == 1 then
      local name = pandoc.utils.stringify(b)
      if in_refs then
        table.insert(out, latex('\\par\\endgroup'))
        in_refs = false
      end
      if name == 'References' then
        table.insert(out, latex('\\clearpage\\ifdefined\\nolinenumbers\\nolinenumbers\\fi'))
      elseif name == 'Tables' then
        -- tables and figure legends single spaced so each fits a page
        table.insert(out, latex('\\clearpage\\singlespacing'))
      elseif newpage[name] then
        table.insert(out, latex('\\clearpage'))
      end
      table.insert(out, b)
      if name == 'References' then
        table.insert(out, latex(
          '\\begingroup\\setlength{\\leftskip}{0.5in}' ..
          '\\setlength{\\parindent}{-0.5in}'))
        in_refs = true
      end
      section = name
      first_item = true
    else
      -- One table or figure per page: break before each "**Table N.**"
      -- legend (Tables) or each image (Figures), except the first.
      local starts_item = false
      if section == 'Tables' and b.t == 'Para' then
        starts_item = pandoc.utils.stringify(b):match('^Table %d+%.') ~= nil
      elseif section == 'Figures' and b.t == 'Para' and #b.content == 1
          and (b.content[1].t == 'Image') then
        starts_item = true
      elseif section == 'Figures' and b.t == 'Figure' then
        starts_item = true
      end
      if starts_item then
        if not first_item then table.insert(out, latex('\\clearpage')) end
        first_item = false
      end
      table.insert(out, b)
    end
  end
  if in_refs then table.insert(out, latex('\\par\\endgroup')) end
  if doc.meta.runningtitle then
    local rt = pandoc.utils.stringify(doc.meta.runningtitle)
    table.insert(out, 1, latex('\\renewcommand{\\runningtitle}{' .. rt .. '}'))
  end
  doc.blocks = out
  return doc
end
