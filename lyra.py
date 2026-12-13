import os
import re

with open('./text_lyra.txt') as f:

    text = f.read()


matches = re.findall(r"\([\w\s\$\<\>\,\:\[\]\+\=\&\%\~\^\'\n£]+\)", text, flags=re.MULTILINE | re.IGNORECASE)

matches_with_square_brackets  = [m for m in matches if '[' in m]

print(f'There are {len(matches)} clauses, {len(matches_with_square_brackets)} contain [] brackets')