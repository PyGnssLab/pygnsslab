"""Colours of the code, those of the theory book on the website."""

from pygments.style import Style
from pygments.token import Comment, Error, Generic, Keyword, Name, Number, Operator, String, Token


class Light(Style):
    background_color = "#f1f6fa"
    styles = {Token: "#0f3356", Comment: "#566d83", Keyword: "#1f5fae", Operator.Word: "#1f5fae", Name.Builtin: "#0f3356", Name.Decorator: "#1f5fae",
              String: "#226440", Number: "#8f4a07", Generic.Prompt: "#566d83", Error: "#0f3356"}


class Dark(Style):
    background_color = "#0f273f"
    styles = {Token: "#dbe7f2", Comment: "#93a9be", Keyword: "#8ebcf2", Operator.Word: "#8ebcf2", Name.Builtin: "#dbe7f2", Name.Decorator: "#8ebcf2",
              String: "#8fd0a8", Number: "#f0b765", Generic.Prompt: "#93a9be", Error: "#dbe7f2"}
