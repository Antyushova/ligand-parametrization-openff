from jinja2 import Environment, FileSystemLoader
from pathlib import Path

def generate_html_report(results, output_path):
    """
    results: список словарей вида 
    {'name': 'CHEMBL123', 'status': 'OK', 'max_diff': 0.5, 'rmsd': 0.2, 'image': 'path.png'}
    """
    env = Environment(loader=FileSystemLoader('templates'))
    template = env.get_template('report_template.html')
    
    html_content = template.render(molecules=results)
    
    with open(output_path, 'w', encoding='utf-8') as f:
        f.write(html_content)
