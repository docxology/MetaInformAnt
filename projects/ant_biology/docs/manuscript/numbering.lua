-- Local Pandoc 3 adapter for the manuscript's pandoc-crossref label subset.
-- Discover every label before linking, so a reference may precede its target.
local names = {eq="Equation", tbl="Table", fig="Figure"}
local counts = {eq=0, tbl=0, fig=0}
local labels = {}

local function register(kind, id)
  assert(id and id:match("^" .. kind .. ":[%w%-]+$"), "Expected a " .. kind .. " label")
  assert(not labels[id], "Duplicate label " .. id)
  counts[kind] = counts[kind] + 1
  labels[id] = names[kind] .. " " .. counts[kind]
  return counts[kind]
end

local function caption(node)
  if FORMAT:match("html") then
    local words = node.caption.long[1].content
    words:insert(1, pandoc.Space())
    words:insert(1, pandoc.Strong({pandoc.Str(labels[node.identifier] .. ".")}))
  end
  return node
end

local function equation(para)
  local a = para.content
  if a[1] and a[1].t == "Math" and a[1].mathtype == "DisplayMath" then
    local id = a[#a].text:match("^{#(eq:[%w%-]+)}$")
    local number = register("eq", id)
    a[1].text = a[1].text .. "\\qquad (" .. number .. ")"
    return pandoc.Div({pandoc.Para({a[1]})}, pandoc.Attr(id))
  end
end

local function table_caption(node)
  local words = node.caption.long[1].content
  local id = words[#words].text:match("^{#(tbl:[%w%-]+)}$")
  register("tbl", id)
  words:remove()
  if words[#words].t == "Space" then words:remove() end
  node.identifier = id
  return caption(node)
end

local function reference(cite)
  local id = cite.citations[1].id
  if names[id:match("^(%a+):")] then
    assert(#cite.citations == 1 and labels[id], "Unresolved reference " .. id)
    return pandoc.Link(labels[id], "#" .. id)
  end
end

return {
  {Para=equation, Table=table_caption, Figure=function(f) register("fig", f.identifier); return caption(f) end},
  {Cite=reference},
  {Pandoc=function(doc)
    if FORMAT == "latex" then
      doc.blocks:insert(pandoc.RawBlock("latex", "\\clearpage"))
    end
    return doc
  end}
}
