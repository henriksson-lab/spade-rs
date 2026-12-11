// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2015-2022 Saint Petersburg State University
// Copyright (c) 2011-2014 Saint Petersburg Academic University
// All Rights Reserved. See upstream LICENSE for details.

use std::{
    fmt::Display,
    io::{self, Write},
    marker::PhantomData,
};

pub struct BaseVertex<Id> {
    pub id: Id,
    pub label: String,
    pub href: String,
    pub fill_color: String,
}

impl<Id> BaseVertex<Id> {
    pub fn new(id: Id, label: String, href: String, fill_color: String) -> Self {
        Self {
            id,
            label,
            href,
            fill_color,
        }
    }
}

pub struct BaseEdge<Id> {
    pub from: Id,
    pub to: Id,
    pub label: String,
    pub color: String,
}

impl<Id> BaseEdge<Id> {
    pub fn new(from: Id, to: Id, label: String, color: String) -> Self {
        Self {
            from,
            to,
            label,
            color,
        }
    }
}

pub trait GraphRecorder<Vertex, Edge> {
    fn record_vertex(&mut self, vertex: Vertex) -> io::Result<()>;
    fn record_edge(&mut self, edge: Edge) -> io::Result<()>;
    fn start_graph_record(&mut self, name: &str) -> io::Result<()>;
    fn end_graph_record(&mut self) -> io::Result<()>;
}

pub type PairedVertex<Id> = (BaseVertex<Id>, BaseVertex<Id>);
pub type PairedEdge<Id> = BaseEdge<(Id, Id)>;

struct DotGraphRecorder<'a> {
    output: &'a mut dyn Write,
}

impl DotGraphRecorder<'_> {
    fn record_vertex_id(&mut self, id: impl Display) -> io::Result<()> {
        write!(self.output, "vertex_{id}")
    }

    fn record_parameter(&mut self, name: &str, value: &str) -> io::Result<()> {
        write!(self.output, "{name}=<{value}> ")
    }

    fn record_parameter_in_quotes(&mut self, name: &str, value: &str) -> io::Result<()> {
        write!(self.output, "{name}=\"{}\" ", value.replace('"', "\\\""))
    }

    fn start_graph_record(&mut self, name: &str, paired: bool) -> io::Result<()> {
        writeln!(self.output, "digraph {name} {{")?;
        write!(self.output, "node[")?;
        self.record_parameter("fontname", "Courier")?;
        if paired {
            write!(self.output, ",")?;
        }
        self.record_parameter("penwidth", "1.8")?;
        if paired {
            write!(self.output, ",")?;
            self.record_parameter("shape", "plaintext")?;
        }
        writeln!(self.output, "]")
    }

    fn end_graph_record(&mut self) -> io::Result<()> {
        writeln!(self.output, "}}")
    }
}

pub struct DotSingleGraphRecorder<'a, Id>(DotGraphRecorder<'a>, PhantomData<fn(Id)>);

impl<'a, Id> DotSingleGraphRecorder<'a, Id> {
    pub fn new(output: &'a mut dyn Write) -> Self {
        Self(DotGraphRecorder { output }, PhantomData)
    }
}

impl<Id: Display> GraphRecorder<BaseVertex<Id>, BaseEdge<Id>> for DotSingleGraphRecorder<'_, Id> {
    fn record_vertex(&mut self, vertex: BaseVertex<Id>) -> io::Result<()> {
        self.0.record_vertex_id(vertex.id)?;
        write!(self.0.output, "[")?;
        self.0.record_parameter_in_quotes("label", &vertex.label)?;
        write!(self.0.output, ",style=<filled> ,color=<black> ,")?;
        if !vertex.href.is_empty() {
            self.0.record_parameter_in_quotes("href", &vertex.href)?;
            write!(self.0.output, ",")?;
        }
        self.0.record_parameter("fillcolor", &vertex.fill_color)?;
        writeln!(self.0.output, "]")
    }

    fn record_edge(&mut self, edge: BaseEdge<Id>) -> io::Result<()> {
        self.0.record_vertex_id(edge.from)?;
        write!(self.0.output, "->")?;
        self.0.record_vertex_id(edge.to)?;
        write!(self.0.output, "[")?;
        self.0.record_parameter_in_quotes("label", &edge.label)?;
        write!(self.0.output, ",")?;
        self.0.record_parameter("color", &edge.color)?;
        writeln!(self.0.output, "]")
    }

    fn start_graph_record(&mut self, name: &str) -> io::Result<()> {
        self.0.start_graph_record(name, false)
    }

    fn end_graph_record(&mut self) -> io::Result<()> {
        self.0.end_graph_record()
    }
}

pub struct DotPairedGraphRecorder<'a, Id>(DotGraphRecorder<'a>, PhantomData<fn(Id)>);

impl<'a, Id> DotPairedGraphRecorder<'a, Id> {
    pub fn new(output: &'a mut dyn Write) -> Self {
        Self(DotGraphRecorder { output }, PhantomData)
    }

    fn construct_port_cell(port: &str, href: &str, color: &str) -> String {
        format!(
            "<TD BORDER=\"0\" PORT = \"port_{port}\" color=\"{color}\" bgcolor=\"{color}\" {}></TD>",
            href_attribute(href)
        )
    }

    fn construct_label_cell(label: &str, href: &str, color: &str) -> String {
        format!(
            "<TD BORDER=\"0\" color=\"{color}\" bgcolor=\"{color}\" {}>{}</TD>",
            href_attribute(href),
            html_text(label)
        )
    }

    fn construct_table_entry(vertex: &BaseVertex<impl Display>, reverse: bool) -> String {
        let id = &vertex.id;
        let href = &vertex.href;
        let color = &vertex.fill_color;
        let (left, right) = if reverse {
            ("out", "in")
        } else {
            ("in", "out")
        };
        format!(
            "<TR>{}{}{}</TR>\n",
            Self::construct_port_cell(&format!("{id}_{left}"), href, color),
            Self::construct_label_cell(&vertex.label, href, color),
            Self::construct_port_cell(&format!("{id}_{right}"), href, color),
        )
    }
}

impl<Id: Display> GraphRecorder<PairedVertex<Id>, PairedEdge<Id>>
    for DotPairedGraphRecorder<'_, Id>
{
    fn record_vertex(&mut self, (first, second): PairedVertex<Id>) -> io::Result<()> {
        let id = construct_node_pair_id(&first.id, &second.id);
        self.0.record_vertex_id(id)?;
        write!(
            self.0.output,
            "[label=<<TABLE BORDER=\"1\" CELLSPACING=\"0\" >\n{}{}</TABLE>> ,color=<black> ,URL=</vertex/{}.svg> ]\n",
            Self::construct_table_entry(&first, false),
            Self::construct_table_entry(&second, true),
            first.id,
        )
    }

    fn record_edge(&mut self, edge: PairedEdge<Id>) -> io::Result<()> {
        self.0
            .record_vertex_id(construct_vertex_in_pair_id(&edge.from))?;
        write!(self.0.output, "_out->")?;
        self.0
            .record_vertex_id(construct_vertex_in_pair_id(&edge.to))?;
        write!(self.0.output, "_in[")?;
        self.0.record_parameter_in_quotes("label", &edge.label)?;
        write!(self.0.output, ",")?;
        self.0.record_parameter("color", &edge.color)?;
        writeln!(self.0.output, "]")
    }

    fn start_graph_record(&mut self, name: &str) -> io::Result<()> {
        self.0.start_graph_record(name, true)
    }

    fn end_graph_record(&mut self) -> io::Result<()> {
        self.0.end_graph_record()
    }
}

fn construct_node_pair_id(first: impl Display, second: impl Display) -> String {
    let first = first.to_string();
    let second = second.to_string();
    match first.cmp(&second) {
        std::cmp::Ordering::Less => format!("{first}_{second}"),
        std::cmp::Ordering::Greater => format!("{second}_{first}"),
        std::cmp::Ordering::Equal => first,
    }
}

fn construct_vertex_in_pair_id((vertex, conjugate): &(impl Display, impl Display)) -> String {
    format!(
        "{}:port_{vertex}",
        construct_node_pair_id(vertex, conjugate)
    )
}

fn html_text(text: &str) -> String {
    text.replace('&', "&amp;")
        .replace('<', "&lt;")
        .replace('>', "&gt;")
}

fn href_attribute(href: &str) -> String {
    if href.is_empty() {
        String::new()
    } else {
        format!("href=\"{}\"", html_text(href).replace('"', "&quot;"))
    }
}
