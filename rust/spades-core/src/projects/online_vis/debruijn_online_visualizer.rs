// All Rights Reserved. See upstream LICENSE for details.

use std::io;

use super::{
    debruijn_commands::commands,
    online_visualizer::{OnlineVisualizer, VisConfig},
};

pub fn init(config: VisConfig) -> io::Result<OnlineVisualizer> {
    let mut visualizer = OnlineVisualizer::new(config);
    visualizer.init(&commands())?;
    Ok(visualizer)
}
