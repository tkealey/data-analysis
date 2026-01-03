# -*- coding: utf-8 -*-
"""
Created on Tue Dec 30 11:30:06 2025

@author: Trenton Kealey
"""

import pandas as pd
import nflreadpy as nfl
import numpy as np
import plotly.express as px
import plotly.io as pio
from PIL import Image 
from pathlib import Path
import os
from datetime import date

############################################ SET DIRECTORIES BELOW BEFORE RUNNING ###############################################

graph_path = r'C:\\'
logo_path = r'C:\\'

#%%
'''
This code loads in play-by-play NFL data and uses it to calculate the total offensive EPA and defensive EPA against, as well as the
EPA per play metrics. It then creates and formats an interactive Plotly Express HTML graph.
'''
play_by_play = nfl.load_pbp(2025)
play_by_play = play_by_play.to_pandas() # load in data

play_by_play = play_by_play[play_by_play['week'] > 8] # filter data by week
play_by_play['defense_epa'] = play_by_play['epa'] # create separate column for defensive EPA
oepa = play_by_play.groupby(['posteam']).agg(oepa=('epa', 'sum'), plays = ('posteam', 'count')) # calculate cumulative EPA and # of plays
oepa['oepa_per_play'] = oepa['oepa'] / oepa['plays'] # calculate EPA/play
depa = play_by_play.groupby(['defteam']).agg(depa=('defense_epa', 'sum'), plays = ('posteam', 'count')) # calculate cumulative EPA and # of plays
depa['depa_per_play'] = depa['depa'] / depa['plays'] # calculate EPA/play

epa_df = pd.concat([oepa, depa], axis = 1) # combine into one dataframe

# format dataframe
epa_df.columns = ['Offensive EPA', 'Number of Offensive Plays', 'Offensive EPA/Play', 'Defensive EPA',
                  'Number of Defensive Plays', 'Defensive EPA/Play Against']
epa_df['Team'] = epa_df.index

# build and format scatterplot
# NOTE: you may need to install the font 'Lexend' for this to run properly. This can be done here:
    # https://fonts.google.com/specimen/Lexend or the font can be changed in the code.
    # Lexend is a Google-created font built for readability.
fig = px.scatter(epa_df, x='Offensive EPA/Play', y='Defensive EPA/Play Against', hover_data = "Team",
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
                  title={'text': 'Offensive and Defensive EPA/Play', 'font': dict(family = "Lexend", size=24, color = "rgba(122, 100, 80, 1)")}, 
                  title_subtitle = {'text': 'Weeks 9-17, 2025', 'font': dict(family = "Lexend", size=16, color = "rgba(122, 100, 80, 1)")},
                  title_x=0.5,
                  margin=dict(t=115, b=125))#e0d7c5

# assign each row a logo and add to scatterplot
epa_df['logo_path'] = logo_path + "\\" + epa_df.index.str.lower() + '.png'

for x,y, png in zip(fig.data[0].x, fig.data[0].y, epa_df['logo_path']):
    fig.add_layout_image(
        x=x,
        y=y,
        source=Image.open(png),
        xref="x",
        yref="y",
        sizex=0.02,
        sizey=0.02,
        xanchor="center",
        yanchor="middle",
    )

# add credits annotation at bottom at graph
fig.add_annotation(
    text=f"Created By Trenton Kealey | Created On {date.today().strftime('%B %d, %Y')} | Data Sourced From nflreadpy | Logos From sportslogos.net | Inspired by rbsdm.com/stats & nfleloapp.com/nfl-power-rankings/nfl-epa-tiers",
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
fig.write_html(graph_path + "2025_epa_per_play_weeks_9_17_logos.html")
#%%
'''
This is the same code as above but run through a loop to create the same graph for each year from 1999-2024.
'''

years_list = list(range(1999, 2025))

for i in years_list:
    play_by_play = nfl.load_pbp(i)
    play_by_play = play_by_play.to_pandas()
    if i > 2020:
        play_by_play = play_by_play[(play_by_play['week'] > 8) & (play_by_play['week'] < 18)]
        week_max = 17
    else:
        play_by_play = play_by_play[(play_by_play['week'] > 8) & (play_by_play['week'] < 17)]
        week_max = 16
    play_by_play['defense_epa'] = play_by_play['epa'] # * -1
    oepa = play_by_play.groupby(['posteam']).agg(oepa=('epa', 'sum'), plays = ('posteam', 'count'))
    oepa['oepa_per_play'] = oepa['oepa'] / oepa['plays']
    depa = play_by_play.groupby(['defteam']).agg(depa=('defense_epa', 'sum'), plays = ('posteam', 'count'))
    depa['depa_per_play'] = depa['depa'] / depa['plays']
    
    epa_df = pd.concat([oepa, depa], axis = 1)
    epa_df.columns = ['Offensive EPA', 'Number of Offensive Plays', 'Offensive EPA/Play', 'Defensive EPA',
                      'Number of Defensive Plays', 'Defensive EPA/Play Against']
    epa_df['Team'] = epa_df.index
    epa_df = epa_df[epa_df['Team'].str.len() > 0] # this line is the only difference in code - this removes 17 plays from the 1999 data
    # where the team in possession of the ball 'posteam' is empty
    
    fig = px.scatter(epa_df, x='Offensive EPA/Play', y='Defensive EPA/Play Against', hover_data = "Team",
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
                      title={'text': 'Offensive and Defensive EPA/Play', 'font': dict(family = "Lexend", size=24, color = "rgba(122, 100, 80, 1)")}, 
                      title_subtitle = {'text': f'Weeks 9-{week_max}, {i}', 'font': dict(family = "Lexend", size=16, color = "rgba(122, 100, 80, 1)")},
                      title_x=0.5,
                      margin=dict(t=115, b=125))#e0d7c5

    epa_df['logo_path'] = logo_path + "\\" + epa_df.index.str.lower() + '.png'
    
    for x,y, png in zip(fig.data[0].x, fig.data[0].y, epa_df['logo_path']):
        fig.add_layout_image(
            x=x,
            y=y,
            source=Image.open(png),
            xref="x",
            yref="y",
            sizex=0.02,
            sizey=0.02,
            xanchor="center",
            yanchor="middle",
        )
        
    fig.add_annotation(
        text=f"Created By Trenton Kealey | Created On {date.today().strftime('%B %d, %Y')} | Data Sourced From nflreadpy | Logos From sportslogos.net | Inspired by rbsdm.com/stats & nfleloapp.com/nfl-power-rankings/nfl-epa-tiers",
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
        
    fig.write_html(graph_path + str(i) + "_epa_per_play_weeks_9_17_logos.html")

