import pandas as pd
import nflreadpy as nfl
import numpy as np
import plotly.express as px
from PIL import Image 
from pathlib import Path
import os
from datetime import date

############################################ SET DIRECTORIES BELOW BEFORE RUNNING ###############################################

graph_path = r'C:\your\path\here/'
logo_path = r'C:\your\path\here/'

#%%


pbp = nfl.load_pbp(2025).to_pandas()
pbp = pbp[(pbp['week'] > 8) & (pbp['week'] < 18)] # consolidate
pbp = pbp[(pbp['season_type'] == 'REG') & (pbp['play_type'].isin(['run','pass']))].reset_index(drop=True)

for i in range(0, len(pbp)):
    if pbp.loc[i, 'down'] == 1:
        if pbp.loc[i, 'yards_gained'] / pbp.loc[i, 'ydstogo'] >= 0.5:
            pbp.loc[i, 'successful_play'] = 1
        else:
            pbp.loc[i, 'successful_play'] = 0
    if pbp.loc[i, 'down'] == 2:
            if pbp.loc[i, 'yards_gained'] / pbp.loc[i, 'ydstogo'] >= 0.7:
                pbp.loc[i, 'successful_play'] = 1
            else:
                pbp.loc[i, 'successful_play'] = 0
    if pbp.loc[i, 'down'] == 3 or pbp.loc[i, 'down'] == 4:
            if pbp.loc[i, 'yards_gained'] / pbp.loc[i, 'ydstogo'] >= 1:
                pbp.loc[i, 'successful_play'] = 1
            else:
                pbp.loc[i, 'successful_play'] = 0                

        
off_succ_rate = pbp.groupby(['posteam']).agg(
   {'posteam': ['first', 'count'], 'successful_play': 'sum'})
off_succ_rate.columns = ['team', 'off_plays', 'off_successful_play']

off_succ_rate['Offense Success Rate'] = off_succ_rate['off_successful_play'] / off_succ_rate['off_plays']


def_succ_rate = pbp.groupby(['defteam']).agg(
   {'defteam': ['first', 'count'], 'successful_play': 'sum'})
def_succ_rate.columns = ['team', 'def_plays', 'def_successful_play']

team_succ_rate = pd.merge(off_succ_rate, def_succ_rate, on = 'team')

team_succ_rate['Defense Success Rate'] = team_succ_rate['def_successful_play'] / team_succ_rate['def_plays']

#%%

fig = px.scatter(team_succ_rate, x='Offense Success Rate', y='Defense Success Rate', hover_data = "team",
                 opacity = 0)
fig.update_yaxes(autorange='reversed',
                 gridcolor='rgba(122, 100, 80, 0.75)',
                 linecolor='rgba(122, 100, 80, 1)',
                 linewidth=2.5,
                 title_font=dict(family = "Lexend", size = 18, color="rgba(122, 100, 80, 1)"),
                 tickfont=dict(color="rgba(122, 100, 80, 1)"))
fig.update_xaxes(gridcolor='rgba(122, 100, 80, 0.75)',
                 linecolor='rgba(122, 100, 80, 1)',
                 linewidth=2.5,
                 title_font=dict(family = "Lexend", size = 18, color="rgba(122, 100, 80, 1)"),
                 tickfont=dict(color="rgba(122, 100, 80, 1)"))
fig.update_layout(plot_bgcolor = '#e3ddd1',
                  paper_bgcolor = '#e3ddd1',
                  title={'text': 'Offensive and Defensive Success Rate', 'font': dict(family = "Lexend", size=24, color = "rgba(122, 100, 80, 1)")}, 
                  title_subtitle = {'text': 'Weeks 9-17, 2025', 'font': dict(family = "Lexend", size=16, color = "rgba(122, 100, 80, 1)")},
                  title_x=0.5,
                  margin=dict(t=115, b=125))

# assign each row a logo and add to scatterplot
team_succ_rate['logo_path'] = logo_path + "\\" + team_succ_rate['team'].str.lower() + '.png'

for x,y, png in zip(fig.data[0].x, fig.data[0].y, team_succ_rate['logo_path']):
    fig.add_layout_image(
        x=x,
        y=y,
        source=Image.open(png),
        xref="x",
        yref="y",
        sizex=0.01,
        sizey=0.01,
        xanchor="center",
        yanchor="middle",
    )

# add credits annotation at bottom at graph
fig.add_annotation(
    text=f"Created By Trenton Kealey | Created On {date.today().strftime('%B %d, %Y')} | Data Sourced From nflreadpy | Logos From sportslogos.net", # | Inspired by rbsdm.com/stats & nfleloapp.com/nfl-power-rankings/nfl-epa-tiers",
    showarrow=False,
    xref="paper",
    yref="paper",
    x=0,
    y=-0.15,
    xanchor='left',
    yanchor='bottom', 
    font=dict(
        family="Lexend",
        size=10,
        color="rgba(122, 100, 80, 0.75)"
    ),
    align="left",
)

# save graph as HTML
fig.write_html(graph_path + "/2025_success_rate_weeks_9_17.html")
