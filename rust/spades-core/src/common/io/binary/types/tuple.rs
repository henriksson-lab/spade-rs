// Copyright (c) 2023-2024 SPAdes team
// Copyright (c) 2018-2022 Saint Petersburg State University
// All Rights Reserved
// See file LICENSE for details.

use std::io::{self, Read, Write};

use super::super::{Serializer, bin_read, bin_read_into, bin_write};

// SPAdes writes tuple fields consecutively without an arity prefix.
macro_rules! tuple_serializer {
    ($($ty:ident => $idx:tt),+ $(,)?) => {
        impl<$($ty: Serializer),+> Serializer for ($($ty,)+) {
            fn write<W: Write + ?Sized>(&self, stream: &mut W) -> io::Result<()> {
                $(bin_write(stream, &self.$idx)?;)+
                Ok(())
            }

            fn read<R: Read + ?Sized>(stream: &mut R) -> io::Result<Self> {
                Ok(($(bin_read::<$ty, _>(stream)?,)+))
            }

            fn read_into<R: Read + ?Sized>(&mut self, stream: &mut R) -> io::Result<()> {
                $(bin_read_into(stream, &mut self.$idx)?;)+
                Ok(())
            }
        }
    };
}

tuple_serializer!(A => 0);
tuple_serializer!(A => 0, B => 1);
tuple_serializer!(A => 0, B => 1, C => 2);
tuple_serializer!(A => 0, B => 1, C => 2, D => 3);
tuple_serializer!(A => 0, B => 1, C => 2, D => 3, E => 4);
tuple_serializer!(A => 0, B => 1, C => 2, D => 3, E => 4, F => 5);
tuple_serializer!(A => 0, B => 1, C => 2, D => 3, E => 4, F => 5, G => 6);
tuple_serializer!(A => 0, B => 1, C => 2, D => 3, E => 4, F => 5, G => 6, H => 7);
tuple_serializer!(A => 0, B => 1, C => 2, D => 3, E => 4, F => 5, G => 6, H => 7, I => 8);
tuple_serializer!(A => 0, B => 1, C => 2, D => 3, E => 4, F => 5, G => 6, H => 7, I => 8, J => 9);
tuple_serializer!(A => 0, B => 1, C => 2, D => 3, E => 4, F => 5, G => 6, H => 7, I => 8, J => 9, K => 10);
tuple_serializer!(A => 0, B => 1, C => 2, D => 3, E => 4, F => 5, G => 6, H => 7, I => 8, J => 9, K => 10, L => 11);
