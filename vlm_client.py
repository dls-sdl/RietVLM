"""OpenAI-compatible VLM transport with an explicit service address."""
from ipaddress import ip_address
import json
import re
from urllib.parse import urlsplit, urlunsplit


def chat_endpoint(address):
    address = address.strip()
    try:
        parts = urlsplit(address)
        host = parts.hostname
        if parts.port == 0:
            raise ValueError
    except ValueError as exc:
        raise ValueError('VLM 服务地址或端口无效') from exc
    if not host or parts.username is not None or parts.query or parts.fragment or '\\' in address or any(c.isspace() for c in address):
        raise ValueError('请填写 VLM 服务地址，地址中不要包含密钥、查询参数或空格')
    local = host == 'localhost'
    if not local:
        try:
            local = ip_address(host).is_loopback
        except ValueError:
            pass
    if parts.scheme != 'https' and not (parts.scheme == 'http' and local):
        raise ValueError('服务地址请使用 HTTPS。本机模型可使用 HTTP 回环地址')
    path = parts.path.rstrip('/')
    if not path.endswith('/chat/completions'):
        path += '/chat/completions'
    return urlunsplit((parts.scheme, parts.netloc, path, '', ''))


class ServiceError(Exception):
    def __init__(self, status):
        self.status = status
        super().__init__(f'HTTP {status}')


def chat_json(endpoint, key, model, messages, max_tokens=2200):
    import requests

    headers = {'Authorization': 'Bearer '+key} if key else {}
    response = requests.post(chat_endpoint(endpoint), headers=headers, timeout=(6, 45),
                             allow_redirects=False, json={'model':model, 'max_tokens':max_tokens,
                                                          'messages':messages})
    if not 200 <= response.status_code < 300:
        raise ServiceError(response.status_code)
    content = response.json()['choices'][0]['message']['content'].strip()
    fenced = re.fullmatch(r'```(?:json)?\s*(.*?)\s*```', content, flags=re.IGNORECASE | re.DOTALL)
    return json.loads(fenced[1] if fenced else content)
