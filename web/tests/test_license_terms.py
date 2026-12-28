from affinage_web.api import templates


def test_about_and_footer_render_cc_by_nc_license_terms():
    html = templates.get_template("about.html").render(
        active="about",
        run_date_short="2026-04-29",
        stats={"genes": 19293},
        prompts={},
    )
    assert "CC BY-NC 4.0" in html
    assert "https://creativecommons.org/licenses/by-nc/4.0/" in html
    assert "MIT" in html
    assert "arXiv:2607.02217" in html
    assert "AI-generated" in html
    assert "human ortholog" in html
    assert "Whitehead Institute" in html
    assert "OpenCell" in html
    assert 'href="/about#license"' in html


def test_api_page_renders_reuse_callout():
    html = templates.get_template("api.html").render(active="api")
    assert "CC BY-NC 4.0" in html
    assert "https://creativecommons.org/licenses/by-nc/4.0/" in html
    assert "arXiv:2607.02217" in html
    assert "/api/version" in html
    assert "human ortholog" in html
    assert "/about#license" in html
